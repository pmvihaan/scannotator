"""Stages 7-9: three ways to name cell types.

A. marker_scoring  - classic: score each cell against known marker genes
B. train_classifier - machine learning: learn from labelled cells, predict held-out cells
C. annotate_clusters_llm - LLM: read a cluster's top genes and name it
"""
import hashlib
import json
import os
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

from . import config as C


# ---------------------------------------------------------------- shared helper
def cluster_majority(labels: pd.Series, clusters: pd.Series) -> dict:
    """Most common label inside each cluster -> {cluster_id: label}."""
    grouped = labels.groupby(clusters.astype(str).to_numpy(), observed=True)
    return {str(k): v.value_counts().idxmax() for k, v in grouped}


# ------------------------------------------------------------------ A. markers
def marker_scoring(adata, markers=C.PBMC_MARKERS):
    """Score every cell for every cell type; the best-scoring type wins.

    Uses Scanpy's score_genes: mean expression of the marker set minus the mean of
    a random set of expression-matched control genes.
    """
    use_raw = adata.raw is not None
    available = set(adata.raw.var_names if use_raw else adata.var_names)
    scores = {}
    for cell_type, genes in markers.items():
        present = [g for g in genes if g in available]
        if len(present) < 2:
            print(f"    ! skipping {cell_type}: fewer than 2 marker genes found in data")
            continue
        name = "_tmp_score"
        sc.tl.score_genes(adata, present, score_name=name, use_raw=use_raw, random_state=C.SEED)
        scores[cell_type] = adata.obs.pop(name)
    if len(scores) < 2:
        raise ValueError("Need marker genes for at least two cell types.")
    score_df = pd.DataFrame(scores, index=adata.obs_names)
    return score_df.idxmax(axis=1), score_df


# --------------------------------------------------------------- B. classifier
def train_classifier(adata, test_size=C.TEST_SIZE, seed=C.SEED):
    """Logistic regression on gene expression, trained on reference-labelled cells.

    Returns (predictions for ALL cells, boolean held-out mask, top genes per class).
    Honest evaluation uses only the held-out cells.
    """
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split

    ref = adata.obs["reference"].astype(str).to_numpy()
    labeled = np.where(ref != C.UNLABELED)[0]
    X = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X)
    y = ref[labeled]
    try:
        train_idx, test_idx = train_test_split(labeled, test_size=test_size, stratify=y, random_state=seed)
    except ValueError:  # a class too small to stratify
        train_idx, test_idx = train_test_split(labeled, test_size=test_size, random_state=seed)

    clf = LogisticRegression(max_iter=2000, C=0.05, class_weight="balanced")
    clf.fit(X[train_idx], ref[train_idx])
    pred = pd.Series(clf.predict(X), index=adata.obs_names)

    held_out = pd.Series(False, index=adata.obs_names)
    held_out.iloc[test_idx] = True

    top_genes = {}
    if len(clf.classes_) > 2:
        genes = np.asarray(adata.var_names)
        for i, cls in enumerate(clf.classes_):
            top_genes[str(cls)] = genes[np.argsort(clf.coef_[i])[::-1][:8]].tolist()
    return pred, held_out, top_genes


# ---------------------------------------------------------------------- C. LLM
SYSTEM_PROMPT = "You are an expert in single-cell RNA-seq analysis of human immune cells."


def build_prompt(cluster, genes, allowed, tissue=C.TISSUE):
    return (
        f"Tissue: {tissue}.\n"
        "Below are the top differentially expressed genes (most specific first) for ONE "
        "cluster of cells.\n"
        f"Choose the single best matching cell type from this list: {', '.join(allowed)}, {C.UNKNOWN}.\n"
        f'Answer "{C.UNKNOWN}" if the genes do not clearly support any listed type.\n'
        'Respond with JSON only, in exactly this form: {"cell_type": "...", '
        '"confidence": "high|medium|low", "reasoning": "one or two sentences citing specific genes"}\n\n'
        f"Cluster {cluster} top genes: {', '.join(genes)}"
    )


def parse_llm_json(text, allowed):
    """Turn the model's reply into a clean dict; anything odd becomes 'Unknown'."""
    lookup = {a.lower(): a for a in allowed}
    try:
        data = json.loads(re.search(r"\{.*\}", text, re.S).group(0))
    except (AttributeError, json.JSONDecodeError):
        return {"cell_type": C.UNKNOWN, "confidence": "low", "reasoning": "Could not parse model output."}
    cell_type = lookup.get(str(data.get("cell_type", "")).strip().lower(), C.UNKNOWN)
    confidence = str(data.get("confidence", "low")).lower()
    if confidence not in {"high", "medium", "low"}:
        confidence = "low"
    return {"cell_type": cell_type, "confidence": confidence,
            "reasoning": str(data.get("reasoning", ""))[:500]}


def _call_claude(prompt, model):
    try:
        import anthropic
    except ImportError as e:
        raise RuntimeError("Install the SDK first: pip install anthropic") from e
    client = anthropic.Anthropic()
    msg = client.messages.create(
        model=model, max_tokens=400, system=SYSTEM_PROMPT,
        messages=[{"role": "user", "content": prompt}],
    )
    return "".join(b.text for b in msg.content if getattr(b, "type", "") == "text")


def annotate_clusters_llm(cluster_genes, allowed, cache_path, prompts_path,
                          model=None, mode="auto", refresh=False):
    """Name each cluster with an LLM. Returns (results dict or None, status message).

    Order of preference: cached/pasted answers in `cache_path`, then the API (needs
    ANTHROPIC_API_KEY), otherwise the prompts are written to `prompts_path` so you can paste
    them into any chat and save the JSON answers into `cache_path` yourself.
    """
    cache_path, prompts_path = Path(cache_path), Path(prompts_path)
    if mode == "skip":
        return None, "skipped (--llm skip)"
    model = model or os.environ.get("ANNOTATOR_MODEL", C.DEFAULT_MODEL)

    cached = {}
    if cache_path.exists() and not refresh:
        cached = json.loads(cache_path.read_text(encoding="utf-8"))

    results, missing = {}, []
    for cl, genes in cluster_genes.items():
        entry = cached.get(cl)
        # entries without a "genes" field were pasted by hand: accept them
        if entry and ("genes" not in entry or entry["genes"] == genes):
            results[cl] = entry
        else:
            missing.append(cl)

    status = "loaded from cache"
    if missing:
        if os.environ.get("ANTHROPIC_API_KEY"):
            errors = 0
            for cl in missing:
                try:
                    reply = _call_claude(build_prompt(cl, cluster_genes[cl], allowed), model)
                    results[cl] = {**parse_llm_json(reply, allowed), "genes": cluster_genes[cl]}
                except Exception as e:  # keep going; report at the end
                    errors += 1
                    print(f"    ! cluster {cl}: API error: {e}")
                    results[cl] = {"cell_type": C.UNKNOWN, "confidence": "low",
                                   "reasoning": f"API error: {type(e).__name__}",
                                   "genes": cluster_genes[cl], "error": True}
            status = f"called {model} for {len(missing)} cluster(s)" + (f", {errors} failed" if errors else "")
        else:
            lines = ["Paste each prompt into a chat with Claude, then save the answers as JSON in",
                     f"{cache_path} in this form:",
                     '{"0": {"cell_type": "...", "confidence": "high", "reasoning": "..."}, "1": {...}}',
                     "=" * 70]
            for cl in missing:
                lines += [f"\n### CLUSTER {cl}\n", build_prompt(cl, cluster_genes[cl], allowed)]
            prompts_path.parent.mkdir(parents=True, exist_ok=True)
            prompts_path.write_text("\n".join(lines), encoding="utf-8")
            return None, (f"no ANTHROPIC_API_KEY set; prompts written to {prompts_path}. "
                          "Set the key and re-run, or paste answers into the cache file.")

    # cache everything that did not fail
    to_save = {k: v for k, v in results.items() if not v.get("error")}
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(to_save, indent=1), encoding="utf-8")
    return results, status

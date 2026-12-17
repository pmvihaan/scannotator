#!/usr/bin/env python3
"""Run the whole project end to end.

    python run_pipeline.py                 # real PBMC3k data (downloads a few MB)
    python run_pipeline.py --llm skip      # no LLM step
    python run_pipeline.py --resolution 0.8
    python run_pipeline.py --input my_counts.h5ad --reference labelled.h5ad --reference-col cell_type

Outputs go to ./results (figures, cells.csv, clusters.json, metrics.json).
"""
import argparse
import sys
import warnings
from pathlib import Path

import pandas as pd

# Scanpy 1.13 prints many deprecation notices for arguments that still work; hide them
# so the stage-by-stage output stays readable.
warnings.filterwarnings("ignore", category=FutureWarning)
warnings.filterwarnings("ignore", category=UserWarning)

from scannotate import config as C
from scannotate.annotate import (annotate_clusters_llm, cluster_majority, marker_scoring,
                                 train_classifier)
from scannotate.evaluate import evaluate_methods
from scannotate.export import export_results
from scannotate.preprocess import (attach_reference, load_counts, run_qc_and_cluster,
                                   top_markers_per_cluster)
from scannotate.viz import save_confusion, save_dotplot, save_umaps

N_STEPS = 9


def step(i, msg):
    print(f"\n[{i}/{N_STEPS}] {msg}", flush=True)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", help="raw-count .h5ad (default: Scanpy PBMC3k)")
    p.add_argument("--reference", help=".h5ad with reference labels (default: Scanpy pbmc3k_processed)")
    p.add_argument("--reference-col", default="louvain", help="obs column holding reference labels")
    p.add_argument("--out", default="results", help="output folder")
    p.add_argument("--resolution", type=float, default=C.RESOLUTION, help="Leiden resolution")
    p.add_argument("--llm", choices=["auto", "skip"], default="auto",
                   help="auto = use cache, else API if ANTHROPIC_API_KEY is set")
    p.add_argument("--refresh-llm", action="store_true", help="ignore cached LLM answers")
    p.add_argument("--model", help="Claude model id (default from config or ANNOTATOR_MODEL)")
    args = p.parse_args(argv)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    markers = C.PBMC_MARKERS

    step(1, "Loading counts")
    adata = load_counts(args.input)
    print(f"    {adata.n_obs} cells x {adata.n_vars} genes")

    step(2, "QC, normalisation, PCA, UMAP, clustering")
    adata, qc = run_qc_and_cluster(adata, resolution=args.resolution)
    print(f"    kept {qc['cells_final']} cells ({qc['cells_removed_by_qc']} removed by QC), "
          f"{qc['n_hvg']} variable genes, {qc['n_clusters']} clusters")

    step(3, "Finding marker genes for each cluster")
    cluster_genes = top_markers_per_cluster(adata)
    for cl, genes in cluster_genes.items():
        print(f"    cluster {cl}: {', '.join(genes[:6])}")

    step(4, "Attaching reference labels")
    adata, n_lab = attach_reference(adata, args.reference, args.reference_col)
    has_ref = n_lab >= 50
    print(f"    {n_lab} cells have a reference label")
    ref_names = set(adata.obs["reference"]) - {C.UNLABELED}
    if has_ref and not ref_names <= set(markers):
        print(f"    ! reference labels not in PBMC_MARKERS: {sorted(ref_names - set(markers))}. "
              "Edit scannotate/config.py so the names match.")

    step(5, "Method A: marker-gene scoring")
    cell_labels, _ = marker_scoring(adata, markers)
    adata.obs["marker_cell"] = cell_labels.to_numpy()
    cl_map = cluster_majority(cell_labels, adata.obs["leiden"])
    adata.obs["marker_cluster"] = adata.obs["leiden"].astype(str).map(cl_map).to_numpy()
    print("    cluster -> label:", cl_map)

    clf_top = {}
    if has_ref:
        step(6, "Method B: supervised classifier (held-out evaluation)")
        pred, held_out, clf_top = train_classifier(adata)
        adata.obs["clf_cell"] = pred.to_numpy()
        adata.obs["is_test"] = held_out.to_numpy()
        clf_map = cluster_majority(pred, adata.obs["leiden"])
        adata.obs["clf_cluster"] = adata.obs["leiden"].astype(str).map(clf_map).to_numpy()
        print(f"    trained on {int((~held_out & (adata.obs['reference'] != C.UNLABELED)).sum())} cells, "
              f"{int(held_out.sum())} held out")
    else:
        step(6, "Method B skipped (no reference labels)")

    step(7, "Method C: LLM reads each cluster's top genes")
    llm, status = annotate_clusters_llm(
        cluster_genes, list(markers), out / "llm_annotations.json", out / "llm_prompts.txt",
        model=args.model, mode=args.llm, refresh=args.refresh_llm)
    print(f"    {status}")
    if llm:
        adata.obs["llm_cluster"] = adata.obs["leiden"].astype(str).map(
            {k: v["cell_type"] for k, v in llm.items()}).fillna(C.UNKNOWN).to_numpy()
        for cl, r in llm.items():
            print(f"    cluster {cl}: {r['cell_type']} ({r['confidence']})")

    step(8, "Evaluating against the reference")
    method_cols = {"marker_cluster": "marker_cluster", "marker_cell": "marker_cell"}
    if has_ref:
        method_cols.update({"clf_cell": "clf_cell", "clf_cluster": "clf_cluster"})
    if llm:
        method_cols["llm_cluster"] = "llm_cluster"
    metrics = {}
    if has_ref:
        metrics = evaluate_methods(adata, method_cols, adata.obs["is_test"])
        print(f"    {'method':<16}{'cells':>7}{'accuracy':>10}{'macro F1':>10}{'ARI':>8}")
        for name, m in metrics.items():
            print(f"    {name:<16}{m['n']:>7}{m['accuracy']:>10.3f}{m['macro_f1']:>10.3f}{m['ari']:>8.3f}")

    step(9, "Saving figures and app data")
    for col in ["leiden", "reference", "marker_cluster", "clf_cell", "llm_cluster"]:
        if col in adata.obs:
            adata.obs[col] = pd.Categorical(adata.obs[col].astype(str))
    save_umaps(adata, out, ["leiden", "reference", "marker_cluster", "clf_cell", "llm_cluster"])
    for name, m in metrics.items():
        save_confusion(m, name, out)
    save_dotplot(adata, markers, out)
    label_cols = [c for c in ["marker_cell", "marker_cluster", "clf_cell", "clf_cluster", "llm_cluster"]
                  if c in adata.obs]
    export_results(adata, out, cluster_genes, label_cols, metrics, qc, llm, clf_top, markers)
    try:
        adata.write_h5ad(out / "adata.h5ad")
    except Exception as e:
        print(f"    (could not write adata.h5ad: {e})")

    print(f"\nDone. Results are in {out}/\nNext: streamlit run app.py")
    return 0


if __name__ == "__main__":
    sys.exit(main())

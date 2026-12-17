"""Stage 11b: write the small files the Streamlit app reads (no scanpy needed to view them)."""
import json
from pathlib import Path

import pandas as pd

from . import config as C


def export_results(adata, out_dir, cluster_genes, label_cols, metrics, qc_stats,
                   llm_results, classifier_top_genes, markers):
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # genes the app lets you colour by: curated markers + top 5 per cluster
    raw_names = set(adata.raw.var_names)
    genes = []
    for g in [g for v in markers.values() for g in v] + [g for v in cluster_genes.values() for g in v[:5]]:
        if g in raw_names and g not in genes:
            genes.append(g)

    cells = pd.DataFrame({
        "cell": adata.obs_names,
        "umap1": adata.obsm["X_umap"][:, 0],
        "umap2": adata.obsm["X_umap"][:, 1],
        "leiden": adata.obs["leiden"].astype(str).to_numpy(),
        "reference": adata.obs["reference"].astype(str).to_numpy(),
    })
    for col in label_cols:
        cells[col] = adata.obs[col].astype(str).to_numpy()
    if "is_test" in adata.obs:
        cells["is_test"] = adata.obs["is_test"].to_numpy()
    expr = adata.raw[:, genes].X
    expr = expr.toarray() if hasattr(expr, "toarray") else expr
    for i, g in enumerate(genes):
        cells[f"expr:{g}"] = expr[:, i]
    cells.to_csv(out_dir / "cells.csv", index=False, float_format="%.3f")

    clusters = []
    for cl in sorted(cluster_genes, key=int):
        sub = cells[cells["leiden"] == cl]
        ref_counts = sub["reference"].value_counts()
        entry = {
            "cluster": cl,
            "n_cells": int(len(sub)),
            "top_genes": cluster_genes[cl],
            "reference_majority": str(ref_counts.idxmax()) if len(ref_counts) else "",
            "reference_counts": {str(k): int(v) for k, v in ref_counts.items()},
            "marker_label": sub["marker_cluster"].mode().iat[0] if "marker_cluster" in sub else "",
            "classifier_label": sub["clf_cluster"].mode().iat[0] if "clf_cluster" in sub else "",
            "llm": None,
        }
        if llm_results and cl in llm_results:
            r = llm_results[cl]
            entry["llm"] = {k: r.get(k, "") for k in ("cell_type", "confidence", "reasoning")}
        clusters.append(entry)
    (out_dir / "clusters.json").write_text(json.dumps(clusters, indent=1), encoding="utf-8")

    payload = {"qc": qc_stats, "methods": metrics, "classifier_top_genes": classifier_top_genes,
               "test_size": C.TEST_SIZE}
    (out_dir / "metrics.json").write_text(json.dumps(payload, indent=1), encoding="utf-8")
    return genes

"""Streamlit app: explore the annotation results.   Run:  streamlit run app.py

Reads only results/cells.csv, clusters.json and metrics.json, so it needs no scanpy
and deploys easily (Streamlit Community Cloud, Hugging Face Spaces).
"""
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

RESULTS = Path(os.environ.get("RESULTS_DIR", Path(__file__).parent / "results"))

st.set_page_config(page_title="Single-cell annotation: markers vs ML vs LLM", layout="wide")

METHOD_NAMES = {
    "marker_cluster": "Marker scoring (cluster)",
    "marker_cell": "Marker scoring (per cell)",
    "clf_cluster": "Classifier (cluster vote)",
    "clf_cell": "Classifier (per cell)",
    "llm_cluster": "LLM (cluster)",
}


def natural(s):
    return (0, int(s)) if str(s).isdigit() else (1, str(s))


@st.cache_data
def load(results_dir):
    d = Path(results_dir)
    cells = pd.read_csv(d / "cells.csv")
    clusters = json.loads((d / "clusters.json").read_text(encoding="utf-8"))
    metrics = json.loads((d / "metrics.json").read_text(encoding="utf-8"))
    return cells, clusters, metrics


if not (RESULTS / "cells.csv").exists():
    st.error(f"No results found in `{RESULTS}`. Run `python run_pipeline.py` first.")
    st.stop()

cells, clusters, metrics = load(str(RESULTS))
cells["leiden"] = cells["leiden"].astype(str)
genes = [c[5:] for c in cells.columns if c.startswith("expr:")]

st.title("Annotating single cells: markers vs machine learning vs an LLM")
qc = metrics.get("qc", {})
st.caption(
    f"{qc.get('cells_final', len(cells)):,} blood cells · {qc.get('n_clusters', '?')} clusters · "
    f"{qc.get('n_hvg', '?')} variable genes · Leiden resolution {qc.get('resolution', '?')}"
)

tab_umap, tab_compare, tab_cluster, tab_about = st.tabs(
    ["Explore UMAP", "Compare methods", "Cluster details", "About & caveats"])

# ------------------------------------------------------------------ Explore
with tab_umap:
    options = {"Leiden cluster": "leiden", "Reference labels": "reference"}
    options.update({METHOD_NAMES[k]: k for k in METHOD_NAMES if k in cells.columns})
    if genes:
        options["Gene expression"] = "__gene__"
    choice = st.selectbox("Colour cells by", list(options))
    col = options[choice]
    if col == "__gene__":
        gene = st.selectbox("Gene", genes, index=0)
        fig = px.scatter(cells, x="umap1", y="umap2", color=f"expr:{gene}",
                         color_continuous_scale="Viridis", hover_name="cell",
                         labels={f"expr:{gene}": f"{gene} (log-norm)"})
    else:
        d = cells.assign(**{col: cells[col].astype(str)})
        order = sorted(d[col].unique(), key=natural)
        fig = px.scatter(d, x="umap1", y="umap2", color=col, hover_name="cell",
                         category_orders={col: order}, labels={col: choice})
    fig.update_traces(marker=dict(size=5, opacity=0.85))
    fig.update_layout(height=620, legend_title_text="", xaxis_title="UMAP 1", yaxis_title="UMAP 2")
    st.plotly_chart(fig)
    st.caption("Each dot is one cell; nearby dots have similar gene expression. "
               "Switch the colouring to see where the methods agree.")

# ------------------------------------------------------------------ Compare
with tab_compare:
    methods = metrics.get("methods", {})
    if not methods:
        st.info("No evaluation available (no reference labels or no methods were run).")
    else:
        n_test = next(iter(methods.values()))["n"]
        st.write(f"All methods are scored on the **same {n_test:,} held-out cells** "
                 "that the classifier never saw during training.")
        table = pd.DataFrame([
            {"Method": METHOD_NAMES.get(k, k), "Cells": m["n"], "Accuracy": round(m["accuracy"], 3),
             "Macro F1": round(m["macro_f1"], 3), "ARI": round(m["ari"], 3)}
            for k, m in methods.items()])
        st.dataframe(table, hide_index=True)
        bar = px.bar(table, x="Method", y=["Accuracy", "Macro F1"], barmode="group", range_y=[0, 1])
        bar.update_layout(height=380, legend_title_text="")
        st.plotly_chart(bar)

        key = st.selectbox("Confusion matrix for", list(methods), format_func=lambda k: METHOD_NAMES.get(k, k))
        m = methods[key]
        arr = np.array(m["confusion"], dtype=float)
        norm = arr / np.where(arr.sum(1, keepdims=True) == 0, 1, arr.sum(1, keepdims=True))
        heat = px.imshow(norm, x=m["labels"], y=m["labels"], text_auto=".2f", aspect="auto",
                         color_continuous_scale="Blues", zmin=0, zmax=1,
                         labels=dict(x="Predicted", y="Reference", color="Row fraction"))
        heat.update_layout(height=520)
        st.plotly_chart(heat)
        st.caption("Rows are the reference label, columns the predicted label. A bright diagonal is good; "
                   "bright off-diagonal cells show which cell types get confused.")

# ------------------------------------------------------------------ Clusters
with tab_cluster:
    cid = st.selectbox("Cluster", [c["cluster"] for c in clusters])
    c = next(x for x in clusters if x["cluster"] == cid)
    a, b, cc, dd = st.columns(4)
    a.metric("Cells", c["n_cells"])
    b.metric("Reference (majority)", c["reference_majority"] or "n/a")
    cc.metric("Marker scoring", c["marker_label"] or "n/a")
    dd.metric("Classifier", c["classifier_label"] or "n/a")
    st.markdown("**Top marker genes:** " + ", ".join(f"`{g}`" for g in c["top_genes"]))
    if c.get("llm"):
        l = c["llm"]
        st.markdown(f"**LLM says:** {l['cell_type']} (confidence: {l['confidence']})")
        st.info(l["reasoning"] or "No reasoning returned.")
    else:
        st.caption("LLM annotation was not run for this project.")
    if c["reference_counts"]:
        rc = pd.DataFrame({"Reference label": list(c["reference_counts"]),
                           "Cells": list(c["reference_counts"].values())})
        st.plotly_chart(px.bar(rc, x="Reference label", y="Cells", height=320))

# --------------------------------------------------------------------- About
with tab_about:
    st.markdown("""
**What this is.** Three ways of naming cell clusters in single-cell RNA-seq data, compared on the same cells:
1. **Marker scoring** - score each cell against known marker genes.
2. **Supervised classifier** - logistic regression trained on labelled cells.
3. **LLM** - a language model reads a cluster's top genes and names it.

**Caveats (please read).**
- The *reference* labels come from the Scanpy PBMC3k tutorial, which annotated clusters by hand using marker
  genes. They are a reference, not absolute ground truth.
- The classifier is trained and tested on the same dataset (a random held-out split), so its score is optimistic
  compared with testing on a completely new dataset.
- PBMC3k is a very well-known dataset; an LLM may have seen it discussed, which could flatter its result.
- Research and education only. Not a diagnostic tool.
""")

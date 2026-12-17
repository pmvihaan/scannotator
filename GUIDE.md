# Pipeline guide

This is a stage-by-stage walkthrough of what the code does and why. The [README](README.md) has the results and how to run it. Numbers below come from the main run (Leiden resolution 0.6) unless stated otherwise.

## Where each stage lives

| Stage | What happens | Code | Printed step |
|---|---|---|---|
| 1 | Load raw counts | `preprocess.load_counts` | 1/9 |
| 2 | Quality control | `preprocess.run_qc_and_cluster` | 2/9 |
| 3 | Normalisation | same function | 2/9 |
| 4 | Variable genes, PCA, UMAP, clustering | same function | 2/9 |
| 5 | Marker genes per cluster | `preprocess.top_markers_per_cluster` | 3/9 |
| 6 | Reference labels | `preprocess.attach_reference` | 4/9 |
| 7 | Method A: marker scoring | `annotate.marker_scoring` | 5/9 |
| 8 | Method B: classifier | `annotate.train_classifier` | 6/9 |
| 9 | Method C: LLM | `annotate.annotate_clusters_llm` | 7/9 |
| 10 | Evaluation | `evaluate.py` | 8/9 |
| 11 | Figures, app data, app | `viz.py`, `export.py`, `app.py` | 9/9 |

All thresholds and the marker list are in `scannotate/config.py`.

## Stage 1: Load the data

PBMC3k is about 2,700 white blood cells from one healthy donor, stored as a table of raw counts: 2,700 cells by 32,738 genes. Each number is how many RNA molecules of that gene were detected in that cell. Most entries are zero, so the table is stored in sparse form. Scanpy downloads the dataset the first time you run the pipeline.

Raw counts matter because QC and normalisation both assume they start from untouched counts.

## Stage 2: Quality control

Cells and genes are filtered with the standard thresholds from the Scanpy tutorial:

- Cells with fewer than 200 detected genes are dropped (empty droplets, debris).
- Cells with more than 2,500 detected genes are dropped (likely two cells captured together, called a doublet).
- Cells with more than 5% mitochondrial reads are dropped (dying cells lose cytoplasmic RNA but keep mitochondrial RNA).
- Genes seen in fewer than 3 cells are dropped.

This removes 62 cells, leaving 2,638 cells and 13,714 genes. For a new dataset, choose thresholds by looking at its distributions instead of reusing these.

## Stage 3: Normalisation

Each cell's counts are scaled to a total of 10,000 and then log-transformed (`log1p`). Some cells are simply sequenced more deeply than others, and without scaling that would look like higher expression. The log keeps very highly expressed genes from dominating.

The raw counts are kept in `adata.layers['counts']`. The normalised values for all genes are saved in `adata.raw`, because the next stage discards most genes and later stages still need them.

## Stage 4: Variable genes, PCA, UMAP and clustering

1. **Highly variable genes.** Keep genes that differ between cells (1,838 here). Genes that look the same everywhere cannot help separate cell types.
2. **Scale and PCA.** Compress the variable genes into 40 summary axes.
3. **Neighbour graph.** Connect each cell to its 10 most similar cells.
4. **UMAP.** Flatten the graph to 2D for plotting. It is for pictures only, so distances between far-apart blobs should not be over-read.
5. **Leiden clustering.** Cut the graph into groups of similar cells. The `resolution` setting controls how fine the groups are.

At resolution 0.6 this gives 7 clusters, and at 0.9 it gives 9. The finer setting did not improve results (see the README).

## Stage 5: Marker genes per cluster

For each cluster, a Wilcoxon test finds genes that are much more active in that cluster than in the rest. The top 15 are kept, requiring an adjusted p-value below 0.05 and a log fold change above 0.25. If fewer than 5 genes pass, it falls back to the top-ranked genes.

These 15 genes are the only information the LLM receives in Stage 9. They are also what a human annotator would look at.

## Stage 6: Reference labels

Scanpy ships `pbmc3k_processed()`, the same cells with cell-type names assigned by hand in the official tutorial. These names are attached to the cells by barcode and used as the reference.

The reference is not ground truth. A person assigned these labels by reading marker genes on clusters of the same data, so scores measure agreement with that annotation.

## Stage 7: Method A, marker scoring

`config.PBMC_MARKERS` lists a few canonical genes per cell type, for example `MS4A1`, `CD79A` and `CD79B` for B cells. Each cell gets a score per type using `scanpy.tl.score_genes`, which is the mean expression of the marker set minus the mean of a random, expression-matched set of control genes. The cell takes the highest-scoring type. A cluster-level label is the most common per-cell label inside the cluster.

It is transparent and needs no training data, but you must already know the markers, and related types that share genes (CD8 T cells and NK cells) blur together.

## Stage 8: Method B, classifier

A logistic regression (`C=0.05`, balanced class weights) learns to predict the reference label from gene expression. It trains on 70% of the labelled cells and is tested on the other 30%, split so every cell type appears in both. That gives 792 held-out cells. The model predicts every cell, but only the held-out cells are scored. Scoring on training cells would be meaningless.

A cluster-level version takes the most common predicted label in each cluster.

## Stage 9: Method C, LLM

For each cluster, the prompt contains the tissue, the cluster's top 15 genes (most specific first) and a fixed list of allowed cell types plus `Unknown`. The reply must be JSON with a cell type, a confidence level (high, medium or low) and one or two sentences of reasoning that cite genes.

Design choices:

- A fixed list makes answers checkable and scoreable.
- Allowing `Unknown` avoids forcing a wrong guess.
- Replies are validated. Anything off the list, or not valid JSON, becomes `Unknown`.
- Answers are cached in `llm_annotations.json` so reruns are free and reproducible.

**Three ways to run it:**

1. Set `ANTHROPIC_API_KEY` and the pipeline calls the API itself. This path is in the code but was not used for the published results.
2. Without a key, the pipeline writes `llm_prompts.txt`. Paste each prompt into a chat, save the JSON answers in `llm_annotations.json`, and rerun. This is how the published results were produced.
3. `--llm skip` leaves the method out.

Hand-pasted answers are matched by cluster number only. If you change the resolution, use a separate `--out` folder so answers cannot attach to the wrong clusters.

## Stage 10: Evaluation

Every method is scored on the same 792 held-out cells against the reference:

- **Accuracy:** the share of cells named correctly. An `Unknown` counts as wrong.
- **Macro F1:** the F1 score of each cell type, averaged with equal weight, so rare types count as much as common ones.
- **ARI (adjusted Rand index):** how well the grouping matches the reference regardless of names. 0 is random and 1 is identical.
- **Confusion matrix:** rows are the reference label and columns are the prediction. A bright diagonal is good, and bright off-diagonal cells show which types get mistaken for which.

Per-cell and per-cluster methods are not directly comparable in difficulty. A per-cell method makes thousands of independent decisions, while a cluster method makes about 7 to 9. Compare like with like.

Reading the main result: the cluster-level methods lose one of CD8 T cells or NK cells, because clustering put them in one cytotoxic cluster. Only the per-cell classifier separates them.

## Stage 11: Outputs and the app

The pipeline writes these files to the output folder (default `results/`):

- `umap_*.png`, `confusion_*.png` and `dotplot_markers.png` for figures
- `cells.csv`, `clusters.json` and `metrics.json`, which the app reads
- `llm_annotations.json`, the cached LLM answers
- `adata.h5ad`, the full processed object (large, git-ignored, not needed by the app)

The app (`streamlit run app.py`) has four tabs: an interactive UMAP you can recolour by method or gene, the method comparison with confusion matrices, per-cluster details including the LLM's reasoning, and the caveats. It needs only pandas, plotly and streamlit, which keeps deployment light.

## Settings worth knowing

| Setting | Where | Effect |
|---|---|---|
| `--resolution` | command line | More or fewer clusters. Try 0.4 to 1.0 |
| `--out` | command line | Output folder. Use a new one per run |
| `RESOLUTION`, QC thresholds, `N_PCS` | `config.py` | Pipeline defaults |
| `PBMC_MARKERS` | `config.py` | Marker lists. Names must match the reference labels exactly |
| `TEST_SIZE` | `config.py` | Held-out fraction for the classifier |

## Glossary

- **Cluster:** a group of cells with similar gene activity.
- **Marker gene:** a gene mostly active in one cell type, such as `MS4A1` in B cells.
- **UMAP:** a 2D map where similar cells sit close together.
- **Held-out cells:** cells kept out of training so the score is honest.
- **Doublet:** two cells captured as one by mistake.
- **Reference labels:** the answer key the methods are graded against.

## Common problems

| Symptom | Fix |
|---|---|
| `ModuleNotFoundError: igraph` | `pip install igraph` |
| Download error on the first run | Check your connection and retry. The data comes from the Scanpy servers |
| Warning that reference labels are not in `PBMC_MARKERS` | Make the names in `config.PBMC_MARKERS` match the reference labels exactly |
| Step 7 says no `ANTHROPIC_API_KEY` | Set the key, or use the paste route described in Stage 9 |
| App says "No results found" | Run `python run_pipeline.py` first, or set `RESULTS_DIR` to your output folder |
| Scanpy install fails on Apple silicon | Upgrade pip first. If numba still fails, install Scanpy with conda |
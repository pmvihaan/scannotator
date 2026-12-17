# Naming cell types in single-cell data: marker genes vs a classifier vs an LLM

I wanted to know how much an LLM really adds to a standard bioinformatics task. So I took about 2,700 human blood cells (the public PBMC3k dataset), named the cell types three different ways, and scored every method on the same held-out cells. There is also a small app for clicking through the results.

**Live demo:** [scannotator.streamlit.app](https://scannotator.streamlit.app)
**Stage-by-stage walkthrough:** [GUIDE.md](GUIDE.md)

## Why I built this

I'm building a portfolio at the intersection of AI and bioinformatics, and I wanted a project small enough to finish properly but real enough to teach me something. Cell-type annotation fits well. Experts do it by hand, there is a reference answer to grade against, and it is a fair test of whether an LLM beats the older, simpler methods. I also wanted to evaluate it carefully, so every method is scored on cells the classifier never trained on, and the limits are written down below.

## The problem in plain terms

In single-cell RNA-seq you measure how active each gene is in thousands of individual cells. The cells come out unlabelled. Working out whether a group of cells is T cells, B cells or monocytes is called annotation, and it is usually done by an expert reading lists of marker genes. This project tries to automate that step and checks how well each approach does.

## What I compared

| Method | How it works | What it needs |
|---|---|---|
| **A. Marker scoring** | Scores each cell against a short list of known marker genes (`scanpy.tl.score_genes`) | A marker list |
| **B. Classifier** | Logistic regression, trained on 70% of the labelled cells and tested on the other 30% | Labelled data |
| **C. LLM** | Claude reads a cluster's top 15 genes and replies with a cell type, a confidence level and a short reason, as JSON. It picks from a fixed list and may answer "Unknown" | Prompts and an LLM |

Cluster-level methods give a whole group of cells one label. Per-cell methods decide cell by cell.

The pipeline: quality control, normalisation, highly variable genes, PCA, UMAP, Leiden clustering, cluster marker genes, annotation, evaluation. After quality control, 2,638 cells and 1,838 variable genes remain. Every score below comes from the same 792 held-out cells.

## Results

Main run, Leiden resolution 0.6 (7 clusters):

| Method | Accuracy | Macro F1 | ARI |
|---|---|---|---|
| Marker scoring (cluster) | 0.864 | 0.794 | 0.874 |
| Marker scoring (per cell) | 0.886 | 0.803 | 0.797 |
| Classifier (cluster vote) | 0.902 | 0.813 | 0.874 |
| **Classifier (per cell)** | **0.961** | **0.944** | **0.912** |
| LLM (cluster) | 0.864 | 0.794 | 0.874 |

Accuracy is the share of cells named correctly. Macro F1 gives every cell type equal weight, so rare types count as much as common ones. ARI measures how well the grouping matches the reference, regardless of names.

I also re-ran everything at resolution 0.9 (9 clusters) to see whether finer clustering would help. Spoiler alert, It did not:

| Method | Accuracy | Macro F1 | ARI |
|---|---|---|---|
| Marker scoring (cluster) | 0.845 | 0.774 | 0.847 |
| Classifier (cluster vote) | 0.883 | 0.794 | 0.843 |
| LLM (cluster) | 0.817 | 0.770 | 0.792 |

The per-cell methods do not use clusters, so their scores are the same in both runs.

![UMAP of the cells coloured by the reference labels](results/umap_reference.png)
*Each dot is one cell. Nearby cells have similar gene activity. Colours are the reference labels.*

![Confusion matrix for marker scoring at cluster level](results/confusion_marker_cluster.png)
*Marker scoring at cluster level. Rows are the reference, columns are the prediction. The empty CD8 column is the main story: 76 CD8 T cells were labelled NK.*

![Confusion matrix for the per-cell classifier](results/confusion_clf_cell.png)
*The per-cell classifier. Most of the weight is on the diagonal, including the CD8 and NK cells.*

## What I found

- **The per-cell classifier was clearly the best** (accuracy 0.961, macro F1 0.944). It was also the only method that told CD8 T cells (F1 0.87) apart from NK cells (F1 0.96).
- **All cluster-level methods hit the same wall.** Clustering put CD8 T cells and NK cells into one cytotoxic cluster: 76 CD8 and 46 NK held-out cells at resolution 0.6, and 77 and 46 at 0.9. Marker scoring and the LLM labelled that cluster NK, so CD8 scored 0.00 and NK only 0.53. The classifier's cluster vote labelled it CD8, so CD8 scored 0.69 and NK 0.00. Whichever label you pick, one cell type is lost, which is why cluster-level macro F1 stays near 0.8.
- **At resolution 0.6 the LLM matched marker scoring exactly.** It reproduced what an expert would do with the marker genes and added a written reason for each call, but no extra accuracy.
- **At resolution 0.9 the LLM scored lowest.** It answered "Unknown" for a 73-cell cluster whose top genes were almost all ribosomal. In the reference, 68 of those cells are CD4 T cells. I think abstaining was the right call for that gene list, but it still counts as wrong in the accuracy.
- **Finer clustering did not help.** The extra clusters split existing groups instead of separating CD8 from NK.

## Caveats

- **The reference is not ground truth.** The labels come from the Scanpy tutorial's manual annotation, which used marker genes on clusters of this same data. So the scores measure agreement with an expert, and the classifier is partly relearning that clustering. Its 0.96 is optimistic.
- **One dataset, one donor.** I did not test on data from a different lab or donor, so I can't say how well any of this transfers.
- **The LLM may have seen this dataset.** PBMC3k is among the most discussed single-cell datasets, so its result may look better than it would on new data.
- **How the LLM step was run.** I pasted the prompts from `results/llm_prompts.txt` into a Claude chat and saved the JSON answers to `results/llm_annotations.json`. The pipeline replays those cached answers. The code can also call the API when `ANTHROPIC_API_KEY` is set, but I did not use that route for these results.
- **Small cell types are noisy.** The held-out set has only 11 dendritic cells and 5 megakaryocytes, so their individual scores move a lot.
- Research and educational use only. This is not a diagnostic tool.

## Run it yourself

```bash
python -m venv .venv
source .venv/bin/activate            # Windows: .venv\Scripts\activate
pip install -r requirements-pipeline.txt
pytest -q                            # optional: end-to-end test on synthetic data, no internet
python run_pipeline.py               # downloads PBMC3k on the first run
streamlit run app.py
```

Useful options: `--llm skip`, `--resolution 0.9`, `--out some_folder`, `--refresh-llm`. To use your own data: `--input counts.h5ad --reference labelled.h5ad --reference-col cell_type`, and edit the marker list in `scannotate/config.py` if it is not blood.

The LLM step reads `llm_annotations.json` from the output folder. If it is missing and no API key is set, the pipeline writes `llm_prompts.txt` for you to paste into a chat. Answers are matched by cluster number only, so use a separate `--out` folder for each resolution.

The app shows the `results/` folder (resolution 0.6). To open the 0.9 run:

```bash
RESULTS_DIR=results_res09 streamlit run app.py      # Windows: set RESULTS_DIR=results_res09, then streamlit run app.py
```

## Project layout

```
run_pipeline.py        one command, 9 steps
app.py                 Streamlit explorer
scannotate/
  config.py            settings and the marker list
  preprocess.py        QC, normalisation, clustering, markers, reference labels
  annotate.py          the three methods
  evaluate.py          accuracy, macro F1, ARI, confusion matrices
  viz.py  export.py    figures and app data
tests/                 synthetic-data end-to-end test
results/               resolution 0.6 outputs (the app reads this)
results_res09/         resolution 0.9 outputs
GUIDE.md               what every stage does and why
```

## What I'd do next

- Re-cluster only the cytotoxic cluster to try to separate CD8 T cells from NK cells.
- Train on PBMC3k and test on a different dataset (PBMC68k) to measure how well it generalises.
- Compare against CellTypist, a published pre-trained annotator.
- Add a confidence threshold, so uncertain cells stay unlabelled, and plot coverage against accuracy.

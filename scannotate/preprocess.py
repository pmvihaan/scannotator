"""Stages 1-5: load data, quality control, normalise, embed, cluster, find markers."""
import anndata as ad
import scanpy as sc

from . import config as C


def load_counts(path=None):
    """Stage 1. Load raw counts: a user .h5ad, or Scanpy's PBMC3k (auto-downloaded)."""
    adata = ad.read_h5ad(path) if path else sc.datasets.pbmc3k()
    adata.var_names_make_unique()
    adata.obs_names_make_unique()
    return adata


def run_qc_and_cluster(adata, resolution=C.RESOLUTION, seed=C.SEED):
    """Stages 2-4. Returns (processed AnnData, dict of QC statistics).

    The returned object has:
      - .X          scaled values for highly variable genes (used by the classifier)
      - .raw        log-normalised values for ALL genes (used for marker scoring / DE)
      - .layers['counts']  raw counts for the kept genes
      - .obs['leiden']     cluster ids; .obsm['X_umap'] 2D embedding
    """
    stats = {"cells_raw": int(adata.n_obs), "genes_raw": int(adata.n_vars)}

    # Stage 2: quality control
    sc.pp.filter_cells(adata, min_genes=C.MIN_GENES)
    sc.pp.filter_genes(adata, min_cells=C.MIN_CELLS)
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
    keep = (adata.obs["n_genes_by_counts"] < C.MAX_GENES) & (adata.obs["pct_counts_mt"] < C.MAX_PCT_MT)
    stats["cells_removed_by_qc"] = int((~keep).sum())
    adata = adata[keep].copy()
    stats["cells_final"] = int(adata.n_obs)
    stats["genes_after_filter"] = int(adata.n_vars)

    # Stage 3: normalise (scale every cell to 10,000 counts, then log1p)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)

    # Stage 4: keep informative genes, embed, cluster
    sc.pp.highly_variable_genes(
        adata, min_mean=C.HVG_MIN_MEAN, max_mean=C.HVG_MAX_MEAN, min_disp=C.HVG_MIN_DISP
    )
    stats["n_hvg"] = int(adata.var["highly_variable"].sum())
    adata.raw = adata  # freeze all-gene log-normalised values before subsetting
    adata = adata[:, adata.var["highly_variable"]].copy()
    sc.pp.scale(adata, max_value=10)

    n_pcs = int(min(C.N_PCS, adata.n_vars - 1, adata.n_obs - 1))
    sc.tl.pca(adata, n_comps=n_pcs, svd_solver="arpack", random_state=seed)
    sc.pp.neighbors(adata, n_neighbors=C.N_NEIGHBORS, n_pcs=n_pcs, random_state=seed)
    sc.tl.umap(adata, random_state=seed)
    sc.tl.leiden(
        adata, resolution=resolution, random_state=seed,
        flavor="igraph", n_iterations=2, directed=False,
    )
    stats["n_clusters"] = int(adata.obs["leiden"].nunique())
    stats["resolution"] = float(resolution)

    # Stage 5: which genes distinguish each cluster?
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon", use_raw=True)
    return adata, stats


def top_markers_per_cluster(adata, n=C.TOP_MARKERS):
    """Stage 5. Top marker genes per cluster, most specific first."""
    df = sc.get.rank_genes_groups_df(adata, group=None)
    out = {}
    for cl, sub in df.groupby("group", observed=True):
        good = sub[(sub["pvals_adj"] < 0.05) & (sub["logfoldchanges"] > 0.25)]
        pick = good if len(good) >= 5 else sub
        out[str(cl)] = pick.sort_values("scores", ascending=False)["names"].head(n).tolist()
    return out


def attach_reference(adata, reference_path=None, col="louvain"):
    """Stage 6. Add adata.obs['reference'] from a labelled dataset (matched by cell barcode).

    Default: Scanpy's pbmc3k_processed, whose 'louvain' column holds the cell-type names
    from the official Scanpy tutorial (manual, marker-based annotation).
    """
    ref = ad.read_h5ad(reference_path) if reference_path else sc.datasets.pbmc3k_processed()
    labels = ref.obs[col].astype(str)
    labels = labels[~labels.index.duplicated()]
    adata.obs["reference"] = labels.reindex(adata.obs_names).fillna(C.UNLABELED).to_numpy()
    n_lab = int((adata.obs["reference"] != C.UNLABELED).sum())
    return adata, n_lab

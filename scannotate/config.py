"""All tunable settings in one place. Edit here to adapt the project.

Each block is labelled with the pipeline stage that uses it (see GUIDE.md).
"""

SEED = 0
TISSUE = "human peripheral blood mononuclear cells (PBMC)"

# Stage 2: quality control
MIN_GENES = 200      # drop cells expressing fewer genes (empty droplets / debris)
MIN_CELLS = 3        # drop genes seen in fewer cells (noise)
MAX_GENES = 2500     # drop cells with too many genes (likely doublets)
MAX_PCT_MT = 5.0     # drop cells with >5% mitochondrial reads (dying cells)

# Stage 3-4: normalisation, feature selection, embedding, clustering
HVG_MIN_MEAN = 0.0125
HVG_MAX_MEAN = 3
HVG_MIN_DISP = 0.5
N_PCS = 40
N_NEIGHBORS = 10
RESOLUTION = 0.6     # higher = more, smaller clusters. Try 0.4 - 1.0.

# Stage 5: how many marker genes per cluster to keep / show the LLM
TOP_MARKERS = 15

# Stage 8: held-out fraction for the supervised classifier
TEST_SIZE = 0.3

UNKNOWN = "Unknown"
UNLABELED = "Unlabeled"
DEFAULT_MODEL = "claude-sonnet-5-5"   # override with --model or env ANNOTATOR_MODEL

# Stage 7: marker genes used by the classic scoring method.
# Keys MUST match the label names in your reference dataset
# (for Scanpy's pbmc3k_processed these are exactly the names below).
PBMC_MARKERS = {
    "CD4 T cells": ["IL7R", "CD3D", "CD3E", "LDHB", "CCR7"],
    "CD8 T cells": ["CD8A", "CD8B", "CCL5", "GZMK", "CD3D"],
    "NK cells": ["GNLY", "NKG7", "GZMB", "PRF1"],
    "B cells": ["MS4A1", "CD79A", "CD79B"],
    "CD14+ Monocytes": ["CD14", "LYZ", "S100A8", "S100A9"],
    "FCGR3A+ Monocytes": ["FCGR3A", "MS4A7", "LST1", "AIF1"],
    "Dendritic cells": ["FCER1A", "CLEC10A", "CST3"],
    "Megakaryocytes": ["PPBP", "PF4", "GNG11"],
}

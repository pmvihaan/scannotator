"""Make a small fake PBMC-like dataset so the whole pipeline can be tested offline."""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scannotate.config import PBMC_MARKERS  # noqa: E402


def make_synthetic(out_dir, n_per_type=100, n_background=1200, seed=0):
    """Write raw.h5ad (counts) and reference.h5ad (labels). Returns their paths."""
    rng = np.random.default_rng(seed)
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    types = list(PBMC_MARKERS)
    marker_genes = sorted({g for v in PBMC_MARKERS.values() for g in v})
    mt_genes = ["MT-CO1", "MT-CO2", "MT-ND1", "MT-ND2", "MT-CYB"]
    background = [f"GENE{i}" for i in range(n_background)]
    genes = background + marker_genes + mt_genes
    idx = {g: i for i, g in enumerate(genes)}

    base = np.concatenate([
        rng.gamma(0.6, 0.7, n_background),   # background genes
        np.full(len(marker_genes), 0.04),     # markers: quiet unless in the right type
        np.full(len(mt_genes), 0.05),         # mitochondrial: low
    ])

    counts, labels = [], []
    for t in types:
        mult = np.ones(len(genes))
        mult[:n_background] = rng.lognormal(0, 0.6, n_background)  # type-specific background
        for g in PBMC_MARKERS[t]:
            mult[idx[g]] = 25.0
        for _ in range(n_per_type):
            depth = rng.lognormal(0, 0.25)
            counts.append(rng.poisson(base * mult * depth))
            labels.append(t)

    counts = np.array(counts, dtype=np.float32)
    barcodes = [f"CELL{i:05d}-1" for i in range(len(counts))]
    raw = ad.AnnData(X=sparse.csr_matrix(counts), obs=pd.DataFrame(index=barcodes),
                     var=pd.DataFrame(index=genes))
    raw_path = out_dir / "raw.h5ad"
    raw.write_h5ad(raw_path)

    keep = rng.random(len(barcodes)) < 0.95   # a few cells lack a reference label
    ref = ad.AnnData(
        X=np.zeros((int(keep.sum()), 1), dtype=np.float32),
        obs=pd.DataFrame({"louvain": pd.Categorical(np.array(labels)[keep])},
                         index=np.array(barcodes)[keep]))
    ref_path = out_dir / "reference.h5ad"
    ref.write_h5ad(ref_path)
    return raw_path, ref_path


if __name__ == "__main__":
    print(make_synthetic(sys.argv[1] if len(sys.argv) > 1 else "synthetic"))

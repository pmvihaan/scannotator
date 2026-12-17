"""Stage 11a: static figures for the README / slides. Failures here never stop the run."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scanpy as sc  # noqa: E402


def _safe(fn, name):
    try:
        fn()
        print(f"    saved {name}")
    except Exception as e:  # figures are nice-to-have
        print(f"    ! could not make {name}: {type(e).__name__}: {e}")
        plt.close("all")


def save_umaps(adata, out_dir, columns):
    for col in columns:
        if col not in adata.obs:
            continue

        def make(col=col):
            ax = sc.pl.umap(adata, color=col, show=False, frameon=False, title=col)
            ax.figure.savefig(out_dir / f"umap_{col}.png", dpi=150, bbox_inches="tight")
            plt.close(ax.figure)

        _safe(make, f"umap_{col}.png")


def save_confusion(metrics_for_method, name, out_dir):
    def make():
        labels = metrics_for_method["labels"]
        cm = np.array(metrics_for_method["confusion"], dtype=float)
        norm = cm / np.where(cm.sum(1, keepdims=True) == 0, 1, cm.sum(1, keepdims=True))
        fig, ax = plt.subplots(figsize=(7, 6))
        im = ax.imshow(norm, cmap="Blues", vmin=0, vmax=1)
        ax.set_xticks(range(len(labels)), labels, rotation=45, ha="right")
        ax.set_yticks(range(len(labels)), labels)
        ax.set_xlabel("Predicted")
        ax.set_ylabel("Reference")
        ax.set_title(f"{name}  (accuracy {metrics_for_method['accuracy']:.2f})")
        for i in range(len(labels)):
            for j in range(len(labels)):
                if cm[i, j]:
                    ax.text(j, i, int(cm[i, j]), ha="center", va="center",
                            color="white" if norm[i, j] > 0.5 else "black", fontsize=8)
        fig.colorbar(im, ax=ax, label="Row fraction")
        fig.savefig(out_dir / f"confusion_{name}.png", dpi=150, bbox_inches="tight")
        plt.close(fig)

    _safe(make, f"confusion_{name}.png")


def save_dotplot(adata, markers, out_dir):
    def make():
        present = {k: [g for g in v if g in adata.raw.var_names] for k, v in markers.items()}
        present = {k: v for k, v in present.items() if v}
        dp = sc.pl.dotplot(adata, present, groupby="leiden", use_raw=True,
                           show=False, return_fig=True)
        dp.savefig(out_dir / "dotplot_markers.png", dpi=150, bbox_inches="tight")
        plt.close("all")

    _safe(make, "dotplot_markers.png")

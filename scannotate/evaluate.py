"""Stage 10: score each method against the reference labels."""
import numpy as np
from sklearn.metrics import (accuracy_score, adjusted_rand_score, confusion_matrix,
                             f1_score, precision_recall_fscore_support)

from . import config as C


def evaluate(y_true, y_pred):
    y_true, y_pred = np.asarray(y_true, dtype=str), np.asarray(y_pred, dtype=str)
    true_labels = sorted(set(y_true))
    labels = sorted(set(y_true) | set(y_pred))
    _, _, f1_each, _ = precision_recall_fscore_support(
        y_true, y_pred, labels=true_labels, zero_division=0)
    return {
        "n": int(len(y_true)),
        "accuracy": float(accuracy_score(y_true, y_pred)),
        "macro_f1": float(f1_score(y_true, y_pred, labels=true_labels, average="macro", zero_division=0)),
        "ari": float(adjusted_rand_score(y_true, y_pred)),
        "per_class_f1": {lab: float(v) for lab, v in zip(true_labels, f1_each)},
        "labels": labels,
        "confusion": confusion_matrix(y_true, y_pred, labels=labels).tolist(),
    }


def evaluate_methods(adata, method_cols, mask):
    """Evaluate every label column on the same cells (held-out and reference-labelled)."""
    use = mask & (adata.obs["reference"] != C.UNLABELED)
    truth = adata.obs.loc[use, "reference"]
    return {name: evaluate(truth, adata.obs.loc[use, col]) for name, col in method_cols.items()}

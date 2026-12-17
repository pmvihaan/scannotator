"""Smoke test: run the full pipeline on synthetic data (no internet, no API key needed).

    pytest -q
"""
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "tests"))

import run_pipeline  # noqa: E402
from make_synthetic import make_synthetic  # noqa: E402


def test_pipeline_end_to_end(tmp_path):
    raw, ref = make_synthetic(tmp_path / "data")
    out = tmp_path / "results"
    code = run_pipeline.main(["--input", str(raw), "--reference", str(ref),
                              "--out", str(out), "--llm", "skip"])
    assert code == 0
    for name in ["cells.csv", "clusters.json", "metrics.json"]:
        assert (out / name).exists(), name

    metrics = json.loads((out / "metrics.json").read_text())
    methods = metrics["methods"]
    assert {"marker_cluster", "marker_cell", "clf_cell", "clf_cluster"} <= set(methods)
    # the synthetic cell types are cleanly separable, so good methods should do well
    assert methods["marker_cluster"]["accuracy"] > 0.8
    assert methods["clf_cell"]["accuracy"] > 0.8
    # every method is scored on the same held-out cells
    assert len({m["n"] for m in methods.values()}) == 1

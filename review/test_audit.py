import numpy as np
import pandas as pd
import pytest
from review.conformance import RES, evaluate
from review.replay import digest
from cellpca_adapters import get_adapter, largest_principal_angle
from r_bridge import compare_py_vs_r as bridge


def test_archive_and_duplicate_guard():
    raw = pd.read_csv(RES / "py_vs_r_angles_raw.csv")
    summary = pd.read_csv(RES / "py_vs_r_summary.csv")
    result = evaluate(raw, summary)
    assert len(result) == 48
    with pytest.raises(ValueError, match="Duplicate"):
        evaluate(pd.concat([raw,raw.head(1)]), summary)
    with pytest.raises(ValueError, match="Incomplete"):
        evaluate(raw.iloc[1:], summary)
    summary.loc[0,"med_py_vs_U"] += 1
    with pytest.raises(AssertionError):
        evaluate(raw, summary)


def test_control_input():
    row = pd.read_csv(RES/"replay.csv").query("p==20 and gamma==6 and seed==1000").iloc[0]
    with np.load(RES/"control_p20_g6_s1000.npz") as arrays:
        for name in ("X","U","mask","pca","cellpca"):
            assert digest(arrays[name]) == row[name+"_hash"]
        for method in ("pca","cellpca"):
            V = get_adapter(method)(arrays["X"])
            assert largest_principal_angle(V, arrays[method]) < 1e-6


def test_cache_input(monkeypatch):
    key = bridge.key_of(20, 6, 1000)
    original = bridge.generate
    def changed(*args):
        X, U = original(*args)
        return X + 1, U
    monkeypatch.setattr(bridge,"generate",changed)
    bridge.key_of.cache_clear()
    try:
        assert bridge.key_of(20, 6, 1000) != key
    finally:
        bridge.key_of.cache_clear()

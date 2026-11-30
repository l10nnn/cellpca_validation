"""Unit tests for the optional black-box R CLI bridge (mocked subprocess, no R required)."""
import subprocess
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from cellpca_adapters.r_bridge import RReferenceAdapter, _build_r_script


def test_r_bridge_validation_and_script_generation(tmp_path: Path):
    with pytest.raises(ValueError, match="method must be"):
        RReferenceAdapter(method="invalid")  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="cellpca_code_path is required"):
        RReferenceAdapter(method="cellpca")

    s_mp = _build_r_script("macropca", scale=True, fast_ddc=True)
    assert "MacroPCA(" in s_mp and "scale = TRUE" in s_mp and "fastDDC = TRUE" in s_mp
    s_cp = _build_r_script("cellpca", scale=False, fast_ddc=False)
    assert "cellPCA(" in s_cp and "source(args[5])" in s_cp

    missing_code = tmp_path / "no_such_cellPCA.R"
    ad = RReferenceAdapter(method="cellpca", cellpca_code_path=missing_code)
    with pytest.raises(FileNotFoundError, match="cellPCA R code not found"):
        ad.fit(np.ones((10, 4)), q=2)


def test_r_bridge_macropca_and_cellpca_roundtrip(monkeypatch, tmp_path: Path):
    X = np.random.default_rng(0).normal(size=(20, 6))
    X[1, 2] = np.nan

    def fake_run(cmd, env, capture_output, text, timeout):
        # cmd = [rscript, driver.R, in_csv, q, out_v, out_flags, (optional cellPCA_code.R)]
        in_csv = Path(cmd[2])
        q = int(cmd[3])
        out_v = Path(cmd[4])
        out_flags = Path(cmd[5])
        loaded = np.loadtxt(in_csv, delimiter=",")
        assert loaded.shape == X.shape
        assert np.isnan(loaded[1, 2])
        V = np.eye(X.shape[1], q)
        flags = np.zeros(X.shape, dtype=int)
        flags[0, 0] = 1
        np.savetxt(out_v, V, delimiter=",")
        np.savetxt(out_flags, flags, delimiter=",", fmt="%d")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(subprocess, "run", fake_run)

    res_mp = RReferenceAdapter(method="macropca", rscript="Rscript", rlib="/tmp/rlib").fit(X, q=2)
    assert res_mp.loadings.shape == (6, 2)
    assert res_mp.cell_flags is not None and bool(res_mp.cell_flags[0, 0])
    assert res_mp.metadata["r_method"] == "macropca"

    dummy_code = tmp_path / "cellPCA_code.R"
    dummy_code.write_text("# stub\n", encoding="utf-8")
    res_cp = RReferenceAdapter(method="cellpca", cellpca_code_path=dummy_code, rscript="Rscript").fit(X, q=2)
    assert res_cp.loadings.shape == (6, 2)
    assert res_cp.metadata["r_method"] == "cellpca"


def test_r_bridge_error_paths(monkeypatch):
    X = np.random.default_rng(1).normal(size=(15, 5))

    def raise_not_found(*args, **kwargs):
        raise FileNotFoundError("no Rscript")

    monkeypatch.setattr(subprocess, "run", raise_not_found)
    with pytest.raises(FileNotFoundError, match="Rscript executable not found"):
        RReferenceAdapter(method="macropca", rscript="missing_rscript").fit(X, q=2)

    def raise_timeout(*args, **kwargs):
        raise subprocess.TimeoutExpired(cmd="Rscript", timeout=1.0)

    monkeypatch.setattr(subprocess, "run", raise_timeout)
    with pytest.raises(TimeoutError, match="exceeded timeout"):
        RReferenceAdapter(method="macropca", timeout=1.0).fit(X, q=2)

    def fail_rc(*args, **kwargs):
        return SimpleNamespace(returncode=1, stdout="", stderr="Error in library(cellWise)")

    monkeypatch.setattr(subprocess, "run", fail_rc)
    with pytest.raises(RuntimeError, match="Rscript \\(macropca\\) failed"):
        RReferenceAdapter(method="macropca").fit(X, q=2)

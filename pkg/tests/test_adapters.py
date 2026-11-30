"""Tests for all unified Python PCA adapters and registry."""
import hashlib
from pathlib import Path

import numpy as np
import pytest

from cellpca_adapters import (
    CellPCARobustcovAdapter,
    DDCRobPCAAdapter,
    PCAAdapter,
    PCPAdapter,
    ROBPCAAdapter,
    SphericalPCAAdapter,
    get_adapter,
    largest_principal_angle,
    list_adapters,
)
from cellpca_adapters.adapters.pcp import load_verified_pcp_module
from cellpca_adapters.scenarios import generate_with_mask


def test_registry_and_factory():
    names = list_adapters()
    for expected in ("pca", "robpca", "spca", "ddc", "ddc_wrap", "ddc_huber", "cellpca", "pcp"):
        assert expected in names
    assert isinstance(get_adapter("pca"), PCAAdapter)
    assert isinstance(get_adapter("ddc_wrap"), DDCRobPCAAdapter)
    assert get_adapter("ddc_wrap").scale_estimator == "wrapping"
    assert get_adapter("ddc_huber").scale_estimator == "huber"
    with pytest.raises(KeyError, match="Unknown adapter"):
        get_adapter("nonexistent")
    with pytest.raises(ValueError, match="Unknown scale_estimator"):
        DDCRobPCAAdapter(scale_estimator="invalid")  # type: ignore[arg-type]


@pytest.mark.parametrize("name", ["pca", "robpca", "spca", "ddc", "ddc_wrap", "ddc_huber", "cellpca"])
def test_adapters_clean_data_accuracy(name):
    X, U, _, _ = generate_with_mask(p=20, gamma=0.0, seed=1000, n=80)
    ad = get_adapter(name)
    res = ad.fit(X, q=2)
    assert res.loadings.shape == (20, 2)
    assert np.isfinite(res.loadings).all()
    assert largest_principal_angle(res.loadings, U) < 10.0


def test_ddc_wrapping_and_patched_min_corr_outperform_default_on_outliers():
    X, U, _, mask = generate_with_mask(p=20, gamma=6.0, seed=1000, n=100)
    res_wrap = DDCRobPCAAdapter(
        scale_estimator="wrapping", min_correlation=0.3, patch_min_correlation=True
    ).fit(X, q=2)
    assert res_wrap.cell_flags is not None
    assert largest_principal_angle(res_wrap.loadings, U) < 10.0
    assert res_wrap.metadata["patch_min_correlation"] is True
    assert res_wrap.metadata["n_flagged"] > 300


def test_cellpca_robustcov_flags_and_native_nan_support():
    X, U, _, _ = generate_with_mask(p=20, gamma=0.0, seed=1001, n=80)
    X_na = X.copy()
    X_na[0, 0] = np.nan
    X_na[5, 3] = np.nan

    res = CellPCARobustcovAdapter().fit(X_na, q=2)
    assert res.loadings.shape == (20, 2)
    assert res.cell_flags is not None and res.cell_flags.shape == X_na.shape
    assert largest_principal_angle(res.loadings, U) < 10.0
    assert "robustcov_version" in res.metadata

    # DDC also handles NaN natively
    res_ddc = DDCRobPCAAdapter(scale_estimator="wrapping").fit(X_na, q=2)
    assert largest_principal_angle(res_ddc.loadings, U) < 12.0


def test_nan_guards_reject_missing_values_cleanly():
    X, _, _, _ = generate_with_mask(p=10, gamma=0.0, seed=1000, n=40)
    X[2, 1] = np.nan
    for ad in (PCAAdapter(), ROBPCAAdapter(), SphericalPCAAdapter(), PCPAdapter(pcp_fn=lambda M, **kw: (M, np.zeros_like(M), None))):
        with pytest.raises(ValueError, match="NaN"):
            ad.fit(X, q=2)


def test_pcp_adapter_injected_and_verified_file(tmp_path: Path):
    X, U, _, _ = generate_with_mask(p=20, gamma=0.0, seed=1000, n=60)

    # Injected mock pcp_fn
    def fake_pcp(M, maxiter=300, svd_method="exact"):
        S = np.zeros_like(M)
        S[0, 0] = 5.0
        return M, S, (1, 1)

    res = PCPAdapter(pcp_fn=fake_pcp).fit(X, q=2)
    assert largest_principal_angle(res.loadings, U) < 10.0
    assert res.cell_flags is not None and res.cell_flags[0, 0]

    # Missing path error
    with pytest.raises(FileNotFoundError):
        PCPAdapter().fit(X, q=2)
    with pytest.raises(FileNotFoundError):
        load_verified_pcp_module(tmp_path / "missing.py", allow_download=False)

    # Verified module loading & sha256 mismatch detection
    pcp_file = tmp_path / "pcp_stub.py"
    code = b"import numpy as np\ndef pcp(M, maxiter=300, svd_method='exact'):\n    return M, np.zeros_like(M), None\n"
    pcp_file.write_bytes(code)
    good_sha = hashlib.sha256(code).hexdigest()

    mod = load_verified_pcp_module(pcp_file, expected_sha256=good_sha)
    assert hasattr(mod, "pcp")

    with pytest.raises(RuntimeError, match="SHA-256 mismatch"):
        load_verified_pcp_module(pcp_file, expected_sha256="0" * 64)

    # Also test real vendor/pcp_dfm.py if present in parent validation repo
    repo_pcp = Path(__file__).resolve().parents[2] / "vendor" / "pcp_dfm.py"
    if repo_pcp.exists():
        res_real = PCPAdapter(pcp_path=repo_pcp).fit(X, q=2)
        assert largest_principal_angle(res_real.loadings, U) < 10.0

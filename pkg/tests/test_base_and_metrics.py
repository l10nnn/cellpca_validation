"""Tests for base abstractions and validation metrics."""
import numpy as np
import pytest

from cellpca_adapters import (
    BasePCAAdapter,
    FitResult,
    cell_flag_metrics,
    largest_principal_angle,
    normalize_loadings,
    principal_angles,
    validate_matrix,
)


class _DummyAdapter(BasePCAAdapter):
    name = "Dummy"
    short_name = "dummy"

    def __init__(self, transpose=False, bad_flags=False, non_finite=False):
        self.transpose = transpose
        self.bad_flags = bad_flags
        self.non_finite = non_finite

    def _fit_impl(self, X, q):
        n, p = X.shape
        V = np.eye(p, q)
        if self.non_finite:
            V[0, 0] = np.nan
        if self.transpose:
            V = V.T
        flags = np.zeros((n + 1, p), dtype=bool) if self.bad_flags else np.zeros((n, p), dtype=bool)
        return V, flags, {"ok": True}


def test_validate_matrix_happy_and_errors():
    X = np.ones((10, 5))
    arr = validate_matrix(X, q=2)
    assert arr.shape == (10, 5) and arr.dtype == np.float64

    with pytest.raises(ValueError, match="2-D"):
        validate_matrix(np.ones(5), q=1)
    with pytest.raises(ValueError, match="at least 2"):
        validate_matrix(np.ones((1, 5)), q=1)
    with pytest.raises(TypeError, match="integer"):
        validate_matrix(X, q=True)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="1 <= q"):
        validate_matrix(X, q=5)
    with pytest.raises(ValueError, match="infinite"):
        X_inf = X.copy()
        X_inf[0, 0] = np.inf
        validate_matrix(X_inf, q=2)

    X_nan = X.copy()
    X_nan[0, 0] = np.nan
    with pytest.raises(ValueError, match="NaN"):
        validate_matrix(X_nan, q=2, allow_nan=False)
    assert np.isnan(validate_matrix(X_nan, q=2, allow_nan=True)[0, 0])


def test_normalize_loadings_orientations_and_errors():
    V = np.arange(20, dtype=float).reshape(10, 2)
    assert normalize_loadings(V, p=10, q=2).shape == (10, 2)
    assert np.allclose(normalize_loadings(V.T, p=10, q=2), V)
    assert normalize_loadings(np.ones((10, 4)), p=10, q=2).shape == (10, 2)

    with pytest.raises(ValueError, match="2-D"):
        normalize_loadings(np.ones(10), p=10, q=2)
    with pytest.raises(ValueError, match="compatible"):
        normalize_loadings(np.ones((4, 3)), p=10, q=2)
    V_bad = V.copy()
    V_bad[0, 0] = np.inf
    with pytest.raises(RuntimeError, match="non-finite"):
        normalize_loadings(V_bad, p=10, q=2)


def test_base_adapter_contract_and_callable():
    X = np.random.default_rng(0).normal(size=(12, 6))
    ad = _DummyAdapter(transpose=True)
    res = ad.fit(X, q=2)
    assert isinstance(res, FitResult)
    assert res.loadings.shape == (6, 2)
    assert res.cell_flags is not None and res.cell_flags.shape == (12, 6)
    assert res.metadata == {"ok": True}
    assert np.allclose(ad(X, q=2), res.loadings)

    with pytest.raises(RuntimeError, match="cell_flags shape"):
        _DummyAdapter(bad_flags=True).fit(X, q=2)
    with pytest.raises(RuntimeError, match="non-finite"):
        _DummyAdapter(non_finite=True).fit(X, q=2)


def test_principal_angles_invariances_and_known_values():
    rng = np.random.default_rng(42)
    U, _ = np.linalg.qr(rng.normal(size=(20, 2)))
    assert largest_principal_angle(U, U) < 1e-4

    # Rotation, sign flip, arbitrary scaling, non-orthonormal columns
    R = np.array([[np.cos(0.7), -np.sin(0.7)], [np.sin(0.7), np.cos(0.7)]])
    V_scaled = -4.2 * (U @ R) @ np.array([[2.0, 0.5], [0.0, 0.3]])
    assert largest_principal_angle(V_scaled, U) < 1e-4

    # Exact tilt by 0.3 rad in one direction
    w = rng.normal(size=20)
    w -= U @ (U.T @ w)
    w /= np.linalg.norm(w)
    V_tilt = np.column_stack([U[:, 0], np.cos(0.3) * U[:, 1] + np.sin(0.3) * w])
    angs = principal_angles(V_tilt, U)
    assert angs[0] < 1e-4
    assert abs(angs[1] - np.degrees(0.3)) < 1e-4

    # Orthogonal direction -> 90 deg
    V_orth = np.column_stack([U[:, 0], w])
    assert abs(largest_principal_angle(V_orth, U) - 90.0) < 1e-4

    with pytest.raises(ValueError, match="2-D"):
        principal_angles(np.ones(5), U)
    with pytest.raises(ValueError, match="Row mismatch"):
        principal_angles(np.ones((5, 2)), U)
    with pytest.raises(ValueError, match="at least one column"):
        principal_angles(np.ones((20, 0)), U)


def test_cell_flag_metrics():
    truth = np.array([[1, 0, 1], [0, 0, 1]], dtype=bool)
    pred = np.array([[1, 1, 0], [0, 0, 1]], dtype=bool)
    m = cell_flag_metrics(pred, truth)
    assert m["tp"] == 2 and m["fp"] == 1 and m["fn"] == 1
    assert np.isclose(m["precision"], 2 / 3)
    assert np.isclose(m["recall"], 2 / 3)
    assert np.isclose(m["f1"], 2 / 3)
    assert np.isclose(m["jaccard"], 2 / 4)

    # With valid_mask excluding the false positive cell (0, 1)
    valid = np.array([[1, 0, 1], [1, 1, 1]], dtype=bool)
    m2 = cell_flag_metrics(pred, truth, valid_mask=valid)
    assert m2["fp"] == 0 and np.isclose(m2["precision"], 1.0)

    # Empty masks -> jaccard = 1.0, precision/recall/f1 = nan
    empty = np.zeros((2, 2), dtype=bool)
    m3 = cell_flag_metrics(empty, empty)
    assert m3["jaccard"] == 1.0 and np.isnan(m3["f1"])

    with pytest.raises(ValueError, match="Shape mismatch"):
        cell_flag_metrics(np.zeros((2, 2)), np.zeros((2, 3)))
    with pytest.raises(ValueError, match="valid_mask"):
        cell_flag_metrics(pred, truth, valid_mask=np.ones((2, 2)))


def test_nearly_coincident_subspaces():
    basis = np.eye(3)[:, :2]
    tilted = basis.copy()
    tilted[2, 0] = 1e-10
    assert largest_principal_angle(basis, tilted) == pytest.approx(np.degrees(1e-10), abs=1e-14)
    with pytest.raises(ValueError, match="positive rank"):
        principal_angles(basis, np.zeros_like(basis))

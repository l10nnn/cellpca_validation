"""Tests for synthetic contamination scenarios."""
import numpy as np
import pytest

from cellpca_adapters.metrics import largest_principal_angle
from cellpca_adapters.scenarios import (
    DOMINANT_EIGENVALUES,
    SEED_BASE,
    covariance,
    generate,
    generate_with_mask,
)


@pytest.mark.parametrize("p", [20, 200])
def test_covariance_matches_paper_setting(p):
    S, U = covariance(p, np.random.default_rng(SEED_BASE))
    evals = np.sort(np.linalg.eigvalsh(S))[::-1]
    assert np.allclose(evals[:2], DOMINANT_EIGENVALUES[p])
    assert np.isclose(evals[2], 0.11)
    assert np.allclose(evals[3:], 0.10)
    assert np.allclose(U.T @ U, np.eye(2))
    top2 = np.linalg.eigh(S)[1][:, -2:]
    assert largest_principal_angle(top2, U) < 1e-6


def test_covariance_custom_p_and_errors():
    S, U = covariance(10, np.random.default_rng(7))
    evals = np.sort(np.linalg.eigvalsh(S))[::-1]
    assert np.allclose(evals[:2], (5.0, 3.5))
    assert U.shape == (10, 2)
    with pytest.raises(ValueError, match="p must be >= 4"):
        covariance(3, np.random.default_rng(0))


def test_generate_determinism_and_mask():
    X1, U1 = generate(20, 4.0, 1005)
    X2, U2, S2, mask2 = generate_with_mask(20, 4.0, 1005)
    assert np.array_equal(X1, X2)
    assert np.array_equal(U1, U2)
    assert 0.16 < mask2.mean() < 0.24

    X0, _ = generate(20, 0.0, 1005)
    shifted = np.abs(X1 - X0) > 1e-12
    assert np.array_equal(shifted, mask2)

    with pytest.raises(ValueError, match="frac"):
        generate_with_mask(20, 4.0, 1000, frac=1.5)
    with pytest.raises(ValueError, match="n must be >= 2"):
        generate_with_mask(20, 4.0, 1000, n=1)

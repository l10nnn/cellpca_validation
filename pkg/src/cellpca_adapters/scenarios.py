"""Synthetic cellwise-contamination benchmark scenario (approximating Centofanti et al., 2024)."""
from __future__ import annotations

import numpy as np

DOMINANT_EIGENVALUES: dict[int, tuple[float, float]] = {
    20: (9.57, 6.70),
    200: (104.88, 73.42),
}
SEED_BASE: int = 1000


def covariance(p: int, rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(Sigma, U)`` with random orthonormal eigenvectors and true 2-D principal subspace.

    Preserves the exact eigenvalue spectrum and RNG call order of the validation protocol:
    for ``p in {20, 200}`` the published dominant eigenvalues are used; for arbitrary ``p >= 4``
    the dominant eigenvalues scale linearly with ``p``.
    """
    if p < 4:
        raise ValueError(f"p must be >= 4, got {p}")
    if p in DOMINANT_EIGENVALUES:
        d1, d2 = DOMINANT_EIGENVALUES[p]
    else:
        d1, d2 = 0.5 * p, 0.35 * p
    lam = np.r_[d1, d2, 0.11, np.full(p - 3, 0.10)]
    O, _ = np.linalg.qr(rng.normal(size=(p, p)))
    return (O * lam) @ O.T, O[:, :2]


def generate_with_mask(
    p: int,
    gamma: float,
    seed: int,
    n: int = 100,
    frac: float = 0.20,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Generate one contaminated dataset with exact RNG order, returning ``(X, U, Sigma, mask)``."""
    if not (0.0 <= frac <= 1.0):
        raise ValueError(f"frac must be in [0, 1], got {frac}")
    if n < 2:
        raise ValueError(f"n must be >= 2, got {n}")
    rng = np.random.default_rng(seed)
    S, U = covariance(p, rng)
    X = rng.multivariate_normal(np.zeros(p), S, size=n)
    mask = rng.random((n, p)) < frac
    X = X + mask * gamma * np.sqrt(np.diag(S))
    return X, U, S, mask


def generate(
    p: int,
    gamma: float,
    seed: int,
    n: int = 100,
    frac: float = 0.20,
) -> tuple[np.ndarray, np.ndarray]:
    """Generate ``(X, U)`` matching ``scenarios/paper_setting.py`` bit-for-bit."""
    X, U, _, _ = generate_with_mask(p=p, gamma=gamma, seed=seed, n=n, frac=frac)
    return X, U

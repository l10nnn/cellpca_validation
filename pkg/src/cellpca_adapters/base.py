"""Core abstractions for unified PCA adapters."""
from __future__ import annotations

import time
from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any

import numpy as np


@dataclass(frozen=True)
class FitResult:
    """Standardized output returned by every adapter's ``fit()`` method."""

    method: str
    loadings: np.ndarray  # shape (p, q), finite float64
    seconds: float
    cell_flags: np.ndarray | None = None  # optional bool array of shape (n, p)
    metadata: dict[str, Any] = field(default_factory=dict)


def validate_matrix(X: Any, q: int, *, allow_nan: bool = False) -> np.ndarray:
    """Validate input data matrix ``X`` and target subspace dimension ``q``."""
    arr = np.asarray(X, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"X must be a 2-D array, got shape {arr.shape}")
    n, p = arr.shape
    if n < 2 or p < 2:
        raise ValueError(f"X must have at least 2 rows and 2 columns, got shape {arr.shape}")
    if isinstance(q, bool) or not isinstance(q, (int, np.integer)):
        raise TypeError(f"q must be an integer, got {type(q).__name__}")
    if not (1 <= int(q) < min(n, p)):
        raise ValueError(f"q must satisfy 1 <= q < min(n, p)={min(n, p)}, got q={q}")
    if np.isinf(arr).any():
        raise ValueError("X contains infinite values")
    if not allow_nan and np.isnan(arr).any():
        raise ValueError("Input X contains NaN; this adapter does not support missing values natively")
    return arr


def normalize_loadings(V: Any, p: int, q: int) -> np.ndarray:
    """Normalize a loadings array to shape ``(p, q)`` and verify finiteness."""
    arr = np.asarray(V, dtype=np.float64)
    if arr.ndim != 2:
        raise ValueError(f"Loadings must be 2-D, got shape {arr.shape}")
    if arr.shape[0] != p and arr.shape[1] == p:
        arr = arr.T
    if arr.shape[0] != p or arr.shape[1] < q:
        raise ValueError(f"Expected loadings compatible with ({p}, {q}), got {arr.shape}")
    out = np.ascontiguousarray(arr[:, :q], dtype=np.float64)
    if not np.isfinite(out).all():
        raise RuntimeError("Adapter produced non-finite loadings")
    return out


class BasePCAAdapter(ABC):
    """Unified interface implemented by all PCA adapters.

    Subclasses implement ``_fit_impl(X, q)`` and automatically get input validation,
    timing, loadings shape normalization, and callable ``adapter(X, q) -> loadings`` shorthand.
    """

    name: str = "base"
    short_name: str = "base"
    supports_nan: bool = False

    def fit(self, X: Any, q: int = 2) -> FitResult:
        arr = validate_matrix(X, q, allow_nan=self.supports_nan)
        n, p = arr.shape
        t0 = time.perf_counter()
        raw_loadings, cell_flags, meta = self._fit_impl(arr, int(q))
        elapsed = round(time.perf_counter() - t0, 6)
        loadings = normalize_loadings(raw_loadings, p, int(q))
        if cell_flags is not None:
            cell_flags = np.asarray(cell_flags, dtype=bool)
            if cell_flags.shape != (n, p):
                raise RuntimeError(f"cell_flags shape {cell_flags.shape} != input shape {(n, p)}")
        return FitResult(
            method=self.name,
            loadings=loadings,
            seconds=elapsed,
            cell_flags=cell_flags,
            metadata=dict(meta or {}),
        )

    def __call__(self, X: Any, q: int = 2) -> np.ndarray:
        """Callable shorthand compatible with ``fn(X, q) -> (p, q) loadings``."""
        return self.fit(X, q=q).loadings

    @abstractmethod
    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        """Backend-specific fit returning ``(raw_loadings, optional_cell_flags, metadata)``."""

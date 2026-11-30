"""robustcov CellPCA adapter."""
from __future__ import annotations

from typing import Any

import numpy as np

from ..base import BasePCAAdapter


class CellPCARobustcovAdapter(BasePCAAdapter):
    """Cellwise- and casewise-robust PCA via external ``robustcov.CellPCA``."""

    name = "CellPCA (robustcov)"
    short_name = "cellpca"
    supports_nan = True

    def __init__(
        self,
        *,
        max_iter: int = 100,
        tol: float = 1e-5,
        cell_b: float = 1.5,
        cell_c: float = 4.0,
        case_b: float = 1.5,
        case_c: float = 4.0,
    ) -> None:
        self.max_iter = max_iter
        self.tol = tol
        self.cell_b = cell_b
        self.cell_c = cell_c
        self.case_b = case_b
        self.case_c = case_c

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        import robustcov as rc

        model = rc.CellPCA(
            n_components=q,
            max_iter=self.max_iter,
            tol=self.tol,
            cell_b=self.cell_b,
            cell_c=self.cell_c,
            case_b=self.case_b,
            case_c=self.case_c,
        ).fit(X)
        flags = getattr(model, "cell_outlier_mask_", None)
        meta: dict[str, Any] = {
            "robustcov_version": getattr(rc, "__version__", "unknown"),
            "converged": bool(getattr(model, "converged_", True)),
            "n_iter": int(getattr(model, "n_iter_", -1)),
        }
        return np.asarray(model.components_), flags, meta

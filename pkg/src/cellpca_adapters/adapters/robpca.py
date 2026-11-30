"""RobPy ROBPCA adapter (casewise-robust baseline)."""
from __future__ import annotations

from typing import Any

import numpy as np

from ..base import BasePCAAdapter


class ROBPCAAdapter(BasePCAAdapter):
    name = "ROBPCA (RobPy)"
    short_name = "robpca"
    supports_nan = False

    def __init__(self, *, random_seed: int | None = 0, alpha: float = 0.75) -> None:
        self.random_seed = random_seed
        self.alpha = alpha

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        from robpy.pca import ROBPCA

        model = ROBPCA(
            n_components=q, alpha=self.alpha, random_seed=self.random_seed
        ).fit(X)
        return model.components_[:, :q], None, {"alpha": self.alpha}

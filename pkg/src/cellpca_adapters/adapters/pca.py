"""Classical PCA adapter (scikit-learn, non-robust lower bound)."""
from __future__ import annotations

from typing import Any

import numpy as np
from sklearn.decomposition import PCA

from ..base import BasePCAAdapter


class PCAAdapter(BasePCAAdapter):
    name = "PCA (scikit-learn)"
    short_name = "pca"
    supports_nan = False

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        model = PCA(n_components=q).fit(X)
        return model.components_.T, None, {
            "explained_variance_ratio": model.explained_variance_ratio_.tolist(),
        }

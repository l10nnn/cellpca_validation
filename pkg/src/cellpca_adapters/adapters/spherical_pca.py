"""RobPy Spherical PCA (Locantore et al.) adapter with explicit NaN guard."""
from __future__ import annotations

from typing import Any

import numpy as np

from ..base import BasePCAAdapter


class SphericalPCAAdapter(BasePCAAdapter):
    """Rowwise-robust spherical PCA via ``robpy.pca.PCALocantore``.

    Note: ``supports_nan = False`` enforces an upfront ``ValueError`` on ``NaN`` inputs,
    preventing an observed infinite hang in ``PCALocantore.fit()`` when missing values are present.
    """

    name = "Spherical PCA (RobPy)"
    short_name = "spca"
    supports_nan = False

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        from robpy.pca import PCALocantore

        model = PCALocantore(n_components=q).fit(X)
        return model.components_[:, :q], None, {}

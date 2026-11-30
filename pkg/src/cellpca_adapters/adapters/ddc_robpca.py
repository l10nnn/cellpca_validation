"""Two-step cellwise-robust DDC -> ROBPCA adapter built on RobPy."""
from __future__ import annotations

from typing import Any, Literal

import numpy as np
import pandas as pd

from ..base import BasePCAAdapter

ScaleOption = Literal["default", "wrapping", "huber"]


def _make_ddc_class(patch_min_correlation: bool):
    from robpy.outliers import DDC

    if not patch_min_correlation:
        return DDC

    class _PatchedDDC(DDC):
        """Workaround for robpy 0.0.6 hardcoding ``>= 0.5`` in ``_get_predicted_values``."""

        def _get_predicted_values(self, X: pd.DataFrame) -> np.ndarray:
            predictions = np.zeros(X.shape)
            for i in range(X.shape[1]):
                weights = np.repeat(
                    [
                        [
                            np.abs(r) * (np.abs(r) >= self.min_correlation) * (idx != i)
                            for idx, r in enumerate(self.robust_correlation_[:, i])
                        ]
                    ],
                    X.shape[0],
                    axis=0,
                ) * ~np.isnan(X.values)
                weights_sum = weights.sum(axis=1).reshape(-1, 1)
                weights = np.divide(
                    weights, weights_sum, out=np.zeros_like(weights), where=weights_sum != 0
                )
                for j in range(X.shape[1]):
                    if np.isnan(self.slopes_[j, i]):
                        continue
                    predictions[:, i] += weights[:, j] * self.slopes_[j, i] * X.iloc[:, j].fillna(0)
            return predictions

    return _PatchedDDC


class DDCRobPCAAdapter(BasePCAAdapter):
    """Manual two-step cellwise-robust PCA: RobPy ``DDC`` imputation followed by ``ROBPCA``.

    Parameters
    ----------
    scale_estimator : {"default", "wrapping", "huber"}, default="default"
        Univariate robust scale estimator passed to ``DDC``:
        - ``"default"``: ``CellwiseOneStepM`` (RobPy default).
        - ``"wrapping"``: ``OneStepWrapping`` (matches ``cellWise::estLocScale(type="wrap")``
          and resolves severe scale inflation under 20% cellwise shifts).
        - ``"huber"``: ``HuberOneStepM``.
    chi2_quantile : float, default=0.99
        Chi-squared quantile for DDC cutoff.
    min_correlation : float, default=0.5
        Minimum pairwise robust correlation for neighbor prediction.
    patch_min_correlation : bool, default=False
        If True, overrides ``DDC._get_predicted_values`` so ``min_correlation < 0.5`` is respected.
    random_seed : int | None, default=0
        Seed passed to downstream ``ROBPCA``.
    """

    name = "DDC->ROBPCA (RobPy)"
    short_name = "ddc"
    supports_nan = True

    def __init__(
        self,
        *,
        scale_estimator: ScaleOption = "default",
        chi2_quantile: float = 0.99,
        min_correlation: float = 0.5,
        patch_min_correlation: bool = False,
        random_seed: int | None = 0,
    ) -> None:
        if scale_estimator not in ("default", "wrapping", "huber"):
            raise ValueError(f"Unknown scale_estimator={scale_estimator!r}")
        self.scale_estimator = scale_estimator
        self.chi2_quantile = chi2_quantile
        self.min_correlation = min_correlation
        self.patch_min_correlation = patch_min_correlation
        self.random_seed = random_seed
        if scale_estimator == "wrapping":
            self.name = "DDC(OneStepWrapping)->ROBPCA (RobPy)"
            self.short_name = "ddc_wrap"
        elif scale_estimator == "huber":
            self.name = "DDC(Huber)->ROBPCA (RobPy)"
            self.short_name = "ddc_huber"

    def _build_scaler(self):
        from robpy.univariate.onestep_m import CellwiseOneStepM, HuberOneStepM, OneStepWrapping

        if self.scale_estimator == "wrapping":
            return OneStepWrapping()
        if self.scale_estimator == "huber":
            return HuberOneStepM()
        return CellwiseOneStepM()

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        from robpy.pca import ROBPCA

        df = pd.DataFrame(X)
        ddc_cls = _make_ddc_class(self.patch_min_correlation)
        ddc = ddc_cls(
            chi2_quantile=self.chi2_quantile,
            min_correlation=self.min_correlation,
            scale_estimator=self._build_scaler(),
        ).fit(df)
        flags = np.asarray(ddc.cellwise_outliers_, dtype=bool)
        imputed = ddc.impute(df, impute_outliers=True).to_numpy(dtype=np.float64)
        robpca = ROBPCA(n_components=q, random_seed=self.random_seed).fit(imputed)
        return robpca.components_[:, :q], flags, {
            "scale_estimator": self.scale_estimator,
            "min_correlation": self.min_correlation,
            "patch_min_correlation": self.patch_min_correlation,
            "n_flagged": int(flags.sum()),
        }

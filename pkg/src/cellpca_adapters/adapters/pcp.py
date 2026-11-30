"""Principal Component Pursuit (PCP) adapter with sha256 verification and NaN guard.

Note: third-party ``dfm/pcp`` (``pcp.py``) is NOT bundled inside this package because its
licence has not been verified. Callers may either pass a local verified ``pcp_path``,
enable opt-in download with pinned sha256 verification, or inject a custom ``pcp_fn``.
"""
from __future__ import annotations

import hashlib
import importlib.util
import urllib.request
from pathlib import Path
from typing import Any, Callable

import numpy as np

from ..base import BasePCAAdapter

PCP_URL = "https://raw.githubusercontent.com/dfm/pcp/main/pcp.py"
PCP_SHA256 = "c888c28761f876e088d4fe7423e4715659de2ea20c4f719b2e5858f206743f79"


def load_verified_pcp_module(
    pcp_path: Path,
    *,
    allow_download: bool = False,
    expected_sha256: str = PCP_SHA256,
    url: str = PCP_URL,
):
    """Load ``pcp.py`` from ``pcp_path`` only if its SHA-256 matches ``expected_sha256``."""
    pcp_path = Path(pcp_path)
    if pcp_path.exists():
        digest = hashlib.sha256(pcp_path.read_bytes()).hexdigest()
        if digest != expected_sha256:
            raise RuntimeError(
                f"SHA-256 mismatch for {pcp_path}: got {digest}, expected {expected_sha256}"
            )
    else:
        if not allow_download:
            raise FileNotFoundError(
                f"{pcp_path} not found and allow_download=False; pass an existing verified pcp.py "
                "or set allow_download=True."
            )
        with urllib.request.urlopen(url, timeout=30) as resp:
            blob = resp.read()
        digest = hashlib.sha256(blob).hexdigest()
        if digest != expected_sha256:
            raise RuntimeError(
                f"Downloaded pcp.py changed upstream (sha256 {digest}, expected {expected_sha256})"
            )
        pcp_path.parent.mkdir(parents=True, exist_ok=True)
        pcp_path.write_bytes(blob)

    spec = importlib.util.spec_from_file_location("cellpca_pcp_vendor", pcp_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load Python module from {pcp_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class PCPAdapter(BasePCAAdapter):
    """Low-rank + sparse decomposition (Principal Component Pursuit).

    Rejects ``NaN`` inputs upfront (``supports_nan = False``) to prevent silent non-convergence
    caused by median centering yielding ``NaN``.
    """

    name = "PCP (dfm/pcp)"
    short_name = "pcp"
    supports_nan = False

    def __init__(
        self,
        *,
        pcp_path: str | Path | None = None,
        allow_download: bool = False,
        maxiter: int = 300,
        svd_method: str = "exact",
        pcp_fn: Callable[..., tuple[np.ndarray, np.ndarray, Any]] | None = None,
    ) -> None:
        self.pcp_path = Path(pcp_path) if pcp_path is not None else None
        self.allow_download = allow_download
        self.maxiter = maxiter
        self.svd_method = svd_method
        self._pcp_fn = pcp_fn

    def _resolve_pcp_fn(self):
        if self._pcp_fn is not None:
            return self._pcp_fn
        if self.pcp_path is None:
            raise FileNotFoundError(
                "No pcp_path or pcp_fn supplied to PCPAdapter (dfm/pcp is not bundled)."
            )
        mod = load_verified_pcp_module(self.pcp_path, allow_download=self.allow_download)
        self._pcp_fn = mod.pcp
        return self._pcp_fn

    def _fit_impl(
        self, X: np.ndarray, q: int
    ) -> tuple[np.ndarray, np.ndarray | None, dict[str, Any]]:
        pcp_fn = self._resolve_pcp_fn()
        centered = X - np.median(X, axis=0)
        L, S, svd_info = pcp_fn(centered, maxiter=self.maxiter, svd_method=self.svd_method)
        vt = np.linalg.svd(L, full_matrices=False)[2]
        flags = np.abs(S) > 1e-8 if S is not None else None
        return vt[:q].T, flags, {"maxiter": self.maxiter, "svd_info_type": type(svd_info).__name__}

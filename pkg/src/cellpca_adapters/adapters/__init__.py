"""Adapter registry and factory helpers."""
from __future__ import annotations

from typing import Any, Callable

from ..base import BasePCAAdapter
from .cellpca_robustcov import CellPCARobustcovAdapter
from .ddc_robpca import DDCRobPCAAdapter
from .pca import PCAAdapter
from .pcp import PCPAdapter
from .robpca import ROBPCAAdapter
from .spherical_pca import SphericalPCAAdapter

ADAPTER_FACTORIES: dict[str, Callable[..., BasePCAAdapter]] = {
    "pca": PCAAdapter,
    "robpca": ROBPCAAdapter,
    "spca": SphericalPCAAdapter,
    "ddc": lambda **kw: DDCRobPCAAdapter(scale_estimator="default", **kw),
    "ddc_wrap": lambda **kw: DDCRobPCAAdapter(scale_estimator="wrapping", **kw),
    "ddc_huber": lambda **kw: DDCRobPCAAdapter(scale_estimator="huber", **kw),
    "cellpca": CellPCARobustcovAdapter,
    "pcp": PCPAdapter,
}


def list_adapters() -> list[str]:
    """Return sorted short names of all registered Python adapters."""
    return sorted(ADAPTER_FACTORIES.keys())


def get_adapter(name: str, **kwargs: Any) -> BasePCAAdapter:
    """Instantiate a registered adapter by short name (e.g. ``'pca'``, ``'cellpca'``, ``'ddc_wrap'``)."""
    key = name.strip().lower()
    if key not in ADAPTER_FACTORIES:
        raise KeyError(f"Unknown adapter {name!r}; available: {', '.join(list_adapters())}")
    return ADAPTER_FACTORIES[key](**kwargs)


__all__ = [
    "ADAPTER_FACTORIES",
    "BasePCAAdapter",
    "CellPCARobustcovAdapter",
    "DDCRobPCAAdapter",
    "PCAAdapter",
    "PCPAdapter",
    "ROBPCAAdapter",
    "SphericalPCAAdapter",
    "get_adapter",
    "list_adapters",
]

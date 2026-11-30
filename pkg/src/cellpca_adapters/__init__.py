"""Unified adapters and validation toolkit for cellwise-robust PCA."""
from .adapters import (
    ADAPTER_FACTORIES,
    CellPCARobustcovAdapter,
    DDCRobPCAAdapter,
    PCAAdapter,
    PCPAdapter,
    ROBPCAAdapter,
    SphericalPCAAdapter,
    get_adapter,
    list_adapters,
)
from .base import BasePCAAdapter, FitResult, normalize_loadings, validate_matrix
from .metrics import cell_flag_metrics, largest_principal_angle, principal_angles
from .r_bridge import RReferenceAdapter
from .runner import evaluate_on_dataset, run_synthetic_grid
from .scenarios import DOMINANT_EIGENVALUES, SEED_BASE, covariance, generate, generate_with_mask

__version__ = "0.1.0"

__all__ = [
    "ADAPTER_FACTORIES",
    "BasePCAAdapter",
    "CellPCARobustcovAdapter",
    "DDCRobPCAAdapter",
    "DOMINANT_EIGENVALUES",
    "FitResult",
    "PCAAdapter",
    "PCPAdapter",
    "ROBPCAAdapter",
    "RReferenceAdapter",
    "SEED_BASE",
    "SphericalPCAAdapter",
    "__version__",
    "cell_flag_metrics",
    "covariance",
    "evaluate_on_dataset",
    "generate",
    "generate_with_mask",
    "get_adapter",
    "largest_principal_angle",
    "list_adapters",
    "normalize_loadings",
    "principal_angles",
    "run_synthetic_grid",
    "validate_matrix",
]

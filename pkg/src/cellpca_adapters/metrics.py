"""Subspace and cellwise-outlier validation metrics."""
from __future__ import annotations

import numpy as np
from scipy.linalg import subspace_angles


def principal_angles(V: np.ndarray, U: np.ndarray) -> np.ndarray:
    """All principal angles (degrees, ascending) between ``span(V)`` and ``span(U)``.

    Both ``V`` and ``U`` are orthonormalized by SciPy, so neither argument needs to be
    pre-orthonormalized, and the metric is invariant to rotation, sign flips, and scaling.
    """
    V_arr = np.asarray(V, dtype=np.float64)
    U_arr = np.asarray(U, dtype=np.float64)
    if V_arr.ndim != 2 or U_arr.ndim != 2:
        raise ValueError(f"V and U must be 2-D matrices, got {V_arr.shape} and {U_arr.shape}")
    if V_arr.shape[0] != U_arr.shape[0]:
        raise ValueError(f"Row mismatch: V has {V_arr.shape[0]} rows, U has {U_arr.shape[0]}")
    if V_arr.shape[1] == 0 or U_arr.shape[1] == 0:
        raise ValueError("V and U must have at least one column")
    # SciPy uses residual sines for small angles where arccos loses precision.
    angles = subspace_angles(V_arr, U_arr)
    if not angles.size:
        raise ValueError("Both subspaces must have positive rank")
    return np.degrees(angles[::-1])


def largest_principal_angle(V: np.ndarray, U: np.ndarray) -> float:
    """Largest principal angle (degrees) between ``span(V)`` and ``span(U)``."""
    return float(principal_angles(V, U)[-1])


def cell_flag_metrics(
    pred: np.ndarray,
    truth: np.ndarray,
    valid_mask: np.ndarray | None = None,
) -> dict[str, float]:
    """Precision, recall, F1, and Jaccard overlap for binary cellwise outlier masks."""
    p_mask = np.asarray(pred, dtype=bool)
    t_mask = np.asarray(truth, dtype=bool)
    if p_mask.shape != t_mask.shape:
        raise ValueError(f"Shape mismatch: pred {p_mask.shape} != truth {t_mask.shape}")
    if valid_mask is not None:
        v_mask = np.asarray(valid_mask, dtype=bool)
        if v_mask.shape != p_mask.shape:
            raise ValueError(f"valid_mask shape {v_mask.shape} != {p_mask.shape}")
        p_mask = p_mask & v_mask
        t_mask = t_mask & v_mask

    tp = int((p_mask & t_mask).sum())
    fp = int((p_mask & ~t_mask).sum())
    fn = int((~p_mask & t_mask).sum())
    union = tp + fp + fn

    precision = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    recall = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    f1 = (2 * tp) / (2 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else float("nan")
    jaccard = tp / union if union > 0 else 1.0
    return {
        "tp": float(tp),
        "fp": float(fp),
        "fn": float(fn),
        "n_flagged": float(tp + fp),
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "jaccard": jaccard,
    }

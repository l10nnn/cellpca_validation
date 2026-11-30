"""Benchmark and pairwise-comparison runner utilities."""
from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
import pandas as pd

from .base import BasePCAAdapter
from .metrics import cell_flag_metrics, largest_principal_angle
from .scenarios import SEED_BASE, generate_with_mask


def evaluate_on_dataset(
    X: np.ndarray,
    adapters: Sequence[BasePCAAdapter],
    *,
    q: int = 2,
    true_subspace: np.ndarray | None = None,
    true_flags: np.ndarray | None = None,
    reference_adapter: BasePCAAdapter | None = None,
    dataset_name: str = "dataset",
) -> pd.DataFrame:
    """Run ``adapters`` on a single matrix ``X`` and return a structured results table.

    Errors are recorded in the ``status`` column rather than silently dropped.
    """
    ref_V: np.ndarray | None = None
    ref_flags: np.ndarray | None = None
    if reference_adapter is not None:
        ref_res = reference_adapter.fit(X, q=q)
        ref_V = ref_res.loadings
        ref_flags = ref_res.cell_flags

    valid_mask = np.isfinite(np.asarray(X, dtype=np.float64))
    rows = []
    for ad in adapters:
        try:
            res = ad.fit(X, q=q)
            ang_u = largest_principal_angle(res.loadings, true_subspace) if true_subspace is not None else float("nan")
            ang_ref = largest_principal_angle(res.loadings, ref_V) if ref_V is not None else float("nan")
            f1_truth = float("nan")
            f1_ref = float("nan")
            if res.cell_flags is not None and true_flags is not None:
                f1_truth = cell_flag_metrics(res.cell_flags, true_flags, valid_mask)["f1"]
            if res.cell_flags is not None and ref_flags is not None:
                f1_ref = cell_flag_metrics(res.cell_flags, ref_flags, valid_mask)["f1"]
            rows.append({
                "dataset": dataset_name,
                "method": ad.name,
                "status": "ok",
                "seconds": res.seconds,
                "angle_vs_truth": ang_u,
                "angle_vs_ref": ang_ref,
                "n_flagged": float(res.cell_flags.sum()) if res.cell_flags is not None else float("nan"),
                "f1_vs_truth": f1_truth,
                "f1_vs_ref": f1_ref,
            })
        except Exception as exc:
            rows.append({
                "dataset": dataset_name,
                "method": ad.name,
                "status": f"error: {type(exc).__name__}: {exc}"[:200],
                "seconds": float("nan"),
                "angle_vs_truth": float("nan"),
                "angle_vs_ref": float("nan"),
                "n_flagged": float("nan"),
                "f1_vs_truth": float("nan"),
                "f1_vs_ref": float("nan"),
            })
    return pd.DataFrame(rows)


def run_synthetic_grid(
    adapters: Sequence[BasePCAAdapter],
    *,
    ps: Iterable[int] = (20,),
    gammas: Iterable[float] = (0.0, 6.0),
    n_seeds: int = 3,
    n: int = 100,
    frac: float = 0.20,
    q: int = 2,
    reference_adapter: BasePCAAdapter | None = None,
) -> pd.DataFrame:
    """Run ``adapters`` across a synthetic ``(p, gamma, seed)`` grid and return per-run rows."""
    frames = []
    for p in ps:
        for gamma in gammas:
            for s in range(n_seeds):
                seed = SEED_BASE + s
                X, U, _, mask = generate_with_mask(p=p, gamma=gamma, seed=seed, n=n, frac=frac)
                df = evaluate_on_dataset(
                    X,
                    adapters,
                    q=q,
                    true_subspace=U,
                    true_flags=mask if gamma > 0 else None,
                    reference_adapter=reference_adapter,
                    dataset_name=f"p{p}_g{gamma:g}_s{seed}",
                )
                df["p"] = p
                df["gamma"] = float(gamma)
                df["seed"] = seed
                frames.append(df)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()

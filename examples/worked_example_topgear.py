"""Runnable worked example for cellpca-adapters (no R required; runs in ~3 seconds).

Demonstrates the unified adapter API, real-world cellwise outlier detection on the
TopGear car dataset (bundled in RobPy, with real missing values), upfront NaN safety
guards, and the OneStepWrapping fix on synthetic heavy cellwise contamination.

Usage:
    python examples/worked_example_topgear.py
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from robpy.datasets import load_topgear
from robpy.univariate.onestep_m import OneStepWrapping

from cellpca_adapters import (
    cell_flag_metrics,
    evaluate_on_dataset,
    get_adapter,
    largest_principal_angle,
)
from cellpca_adapters.scenarios import generate_with_mask

NUMERIC_COLS = [
    "Price",
    "Displacement",
    "BHP",
    "Torque",
    "Acceleration",
    "TopSpeed",
    "MPG",
    "Weight",
    "Length",
    "Width",
    "Height",
]
LOG_COLS = ("Price", "Displacement", "BHP", "Torque", "TopSpeed")


def prepare_topgear() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Canonical cellWise-vignette preprocessing in pure Python (no R needed).

    Returns
    -------
    X_na : DataFrame (n x 11) with real missing values, robustly standardized.
    X_cc : DataFrame (complete cases x 11), zero missing values.
    """
    raw = load_topgear(as_frame=True).data.copy()
    names = (raw["Make"].astype(str) + " " + raw["Model"].astype(str)).tolist()
    if len(names) > 164:
        names[164] = "Mercedes-Benz G"
    df = raw[NUMERIC_COLS].copy()
    df.index = pd.Index(names, name="Car")

    for col in LOG_COLS:
        vals = df[col].to_numpy(dtype=np.float64)
        df[col] = np.where(vals > 0, np.log(vals), np.nan)

    # Match cellWise::checkDataSet(transTG): drop rows with >50% missing across numeric
    # columns (drops Citroen C5 Tourer -> exactly 296 x 11 with 95 real NaNs)
    num_all = raw.drop(columns=["Verdict"], errors="ignore").select_dtypes(include=[np.number])
    keep_rows = (num_all.isna().mean(axis=1) <= 0.5).to_numpy()
    df = df.loc[keep_rows].copy()

    # Robustly standardize columns with OneStepWrapping (analogous to cellWise::estLocScale)
    scaled = pd.DataFrame(index=df.index, columns=df.columns, dtype=np.float64)
    for col in df.columns:
        vals = df[col].dropna().to_numpy(dtype=np.float64)
        est = OneStepWrapping().fit(vals)
        scaled[col] = (df[col] - est.location) / est.scale

    return scaled, scaled.dropna()


def main() -> None:
    warnings.filterwarnings("ignore")

    print("=" * 76)
    print("cellpca-adapters — Worked Real-World Example (TopGear + Synthetic Check)")
    print("=" * 76)

    X_na_df, X_cc_df = prepare_topgear()
    X_na = X_na_df.to_numpy(dtype=np.float64)
    X_cc = X_cc_df.to_numpy(dtype=np.float64)
    n_na = int(np.isnan(X_na).sum())
    print(f"\n[1] TopGear prepared: {X_na.shape[0]} cars x {X_na.shape[1]} features "
          f"({n_na} real NaNs); complete cases: {X_cc.shape[0]} x {X_cc.shape[1]}.")

    # --- Part A: Native NaN handling and upfront safety guards ---
    print("\n[2] Real missing values (TopGear with NaNs): native support vs. safety guards")
    na_adapters = [
        get_adapter("cellpca"),
        get_adapter("ddc_wrap"),
        get_adapter("ddc"),
        get_adapter("spca"),    # guarded: raises ValueError instead of timing out >60s
        get_adapter("robpca"),  # guarded: raises ValueError cleanly
        get_adapter("pca"),     # guarded: raises ValueError cleanly
    ]
    res_na = evaluate_on_dataset(
        X_na, na_adapters, q=2, reference_adapter=get_adapter("cellpca"), dataset_name="TopGear_NA"
    )
    print(res_na[["method", "status", "seconds", "angle_vs_ref", "n_flagged", "f1_vs_ref"]]
          .round(3).to_string(index=False))

    # Show top unanimously flagged iconic cars on TopGear (with real NaNs)
    fit_cp = get_adapter("cellpca").fit(X_na, q=2)
    fit_dw = get_adapter("ddc_wrap").fit(X_na, q=2)
    valid = np.isfinite(X_na)
    both = valid & fit_cp.cell_flags & fit_dw.cell_flags
    ov = cell_flag_metrics(fit_dw.cell_flags, fit_cp.cell_flags, valid_mask=valid)
    print(f"\n    Subspace agreement CellPCA vs. DDC(wrap) on TopGear NA: "
          f"{largest_principal_angle(fit_cp.loadings, fit_dw.loadings):.2f} deg "
          f"(flag F1 = {ov['f1']:.3f}, unanimous cells = {int(both.sum())})")

    flagged_rows = []
    for i, j in zip(*np.where(both)):
        flagged_rows.append((X_na_df.index[i], X_na_df.columns[j], float(X_na[i, j])))
    flagged_rows.sort(key=lambda r: abs(r[2]), reverse=True)
    print("\n    Top 10 unanimously flagged cells (car, feature, OneStepWrapping z-score):")
    for car, feat, z in flagged_rows[:10]:
        print(f"      - {car:<26s} | {feat:<12s} | z = {z:+.2f}")

    # --- Part B: Complete-case TopGear (all 6 adapters comparable on identical rows) ---
    print("\n[3] Complete-case TopGear (245 x 11, q = 2): classical PCA vs. Python CellPCA")
    cc_adapters = [
        get_adapter("cellpca"),
        get_adapter("ddc_wrap"),
        get_adapter("ddc"),
        get_adapter("robpca"),
        get_adapter("spca"),
        get_adapter("pca"),
    ]
    res_cc = evaluate_on_dataset(
        X_cc, cc_adapters, q=2, reference_adapter=get_adapter("cellpca"), dataset_name="TopGear_CC"
    )
    print(res_cc[["method", "status", "seconds", "angle_vs_ref", "n_flagged"]]
          .round(3).to_string(index=False))

    # --- Part C: Synthetic p=20, gamma=6 demonstration of the OneStepWrapping fix ---
    print("\n[4] Synthetic check (n=100, p=20, 20% cells shifted by +6*sigma, seed=1000):")
    X_syn, U_syn, _, mask_syn = generate_with_mask(p=20, gamma=6.0, seed=1000)
    syn_adapters = [
        get_adapter("pca"),
        get_adapter("robpca"),
        get_adapter("ddc"),       # RobPy default CellwiseOneStepM (scale inflated ~1.9x)
        get_adapter("ddc_wrap"),  # OneStepWrapping fix
        get_adapter("cellpca"),   # robustcov (initialization-sensitive at p=20, gamma=6)
    ]
    res_syn = evaluate_on_dataset(
        X_syn, syn_adapters, q=2, true_subspace=U_syn, true_flags=mask_syn, dataset_name="synth_p20_g6"
    )
    print(res_syn[["method", "status", "seconds", "angle_vs_truth", "n_flagged", "f1_vs_truth"]]
          .round(3).to_string(index=False))
    print("\nDone.")


if __name__ == "__main__":
    main()

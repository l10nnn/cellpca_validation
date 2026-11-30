"""Diagnostic and benchmark for robustcov 0.2.1 CellPCA across the full 200-dataset grid.

Tests:
1. Re-runs robustcov 0.2.1 CellPCA (default parameters) on all 200 synthetic datasets
   (p in {20, 200}, gamma in {0, 2, 4, 6}, seeds 1000..1024), recording angle vs U,
   cell-flagging precision/recall/F1, convergence, iterations, and case-weight collapse.
2. Tests sensitivity to case_b/case_c (e.g. disabling casewise downweighting via large
   case_b/case_c, since the synthetic contamination is pure cellwise and 1 - 0.8^20 = 98.8%
   of rows contain at least one contaminated cell) to isolate the root cause of the p=20 failure.
3. Saves per-run results to results/robustcov_021_diagnostic.csv.
"""
import argparse
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import robustcov as rc

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metrics import largest_principal_angle  # noqa: E402
from scenarios.paper_setting import SEED_BASE, covariance  # noqa: E402

OUT_CSV = ROOT / "results" / "robustcov_021_diagnostic.csv"


def generate_with_mask(p, gamma, seed, n=100, frac=0.20):
    rng = np.random.default_rng(seed)
    S, U = covariance(p, rng)
    X = rng.multivariate_normal(np.zeros(p), S, size=n)
    mask = rng.random((n, p)) < frac
    X = X + mask * gamma * np.sqrt(np.diag(S))
    return X, U, mask


def flag_metrics(pred: np.ndarray, truth: np.ndarray):
    pred, truth = pred.astype(bool), truth.astype(bool)
    tp = int((pred & truth).sum())
    fp = int((pred & ~truth).sum())
    fn = int((~pred & truth).sum())
    prec = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    rec = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else float("nan")
    return dict(n_flagged=int(pred.sum()), precision=prec, recall=rec, f1=f1)


def main():
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--ps", nargs="+", type=int, default=[20, 200])
    ap.add_argument("--gammas", nargs="+", type=float, default=[0.0, 2.0, 4.0, 6.0])
    ap.add_argument("--seeds", type=int, default=25)
    a = ap.parse_args()

    print(f"robustcov version: {rc.__version__}", flush=True)
    configs = [
        ("CellPCA (robustcov 0.2.1 default)", dict(n_components=2)),
        ("CellPCA (robustcov 0.2.1, case_b=100, case_c=200)", dict(n_components=2, case_b=100.0, case_c=200.0)),
    ]

    rows = []
    for p in a.ps:
        for g in a.gammas:
            for s in range(a.seeds):
                seed = SEED_BASE + s
                X, U, mask = generate_with_mask(p, g, seed)
                for cname, kwargs in configs:
                    t0 = time.perf_counter()
                    m = rc.CellPCA(**kwargs).fit(X)
                    sec = time.perf_counter() - t0
                    C = np.asarray(m.components_)
                    V = (C.T if C.shape[1] == p else C)[:, :2]
                    ang = largest_principal_angle(V, U)
                    fm = flag_metrics(m.cell_outlier_mask_, mask) if g > 0 else dict(
                        n_flagged=int(m.cell_outlier_mask_.sum()),
                        precision=float("nan"), recall=float("nan"), f1=float("nan"),
                    )
                    rows.append(dict(
                        config=cname, p=p, gamma=g, seed=seed,
                        angle_vs_U=ang,
                        converged=bool(m.converged_),
                        n_iter=int(m.n_iter_),
                        frac_case_zero=float((m.case_weights_ == 0).mean()),
                        med_case_weight=float(np.median(m.case_weights_)),
                        seconds=round(sec, 4),
                        **fm,
                    ))

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    grp = df.groupby(["p", "config", "gamma"]).agg(
        med_ang=("angle_vs_U", "median"),
        q25=("angle_vs_U", lambda x: x.quantile(0.25)),
        q75=("angle_vs_U", lambda x: x.quantile(0.75)),
        conv_rate=("converged", "mean"),
        med_iter=("n_iter", "median"),
        med_case_w=("med_case_weight", "median"),
        prec=("precision", "median"),
        rec=("recall", "median"),
        f1=("f1", "median"),
        med_sec=("seconds", "median"),
    ).reset_index()
    print(grp.round(3).to_string(index=False))


if __name__ == "__main__":
    main()

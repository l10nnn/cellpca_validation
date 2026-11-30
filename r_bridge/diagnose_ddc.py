"""Diagnose RobPy DDC vs R cellWise::DDC (REVIEW.md item D2) on identical synthetic datasets.

Generates datasets with known ground-truth cell contamination mask (same RNG call order as
scenarios/paper_setting.py), runs R cellWise::DDC via Rscript + CSV (black box), runs several
RobPy DDC variants (default, OneStepWrapping, HuberOneStepM, min_correlation=0.3, and a patched
subclass fixing the hardcoded 0.5 threshold in _get_predicted_values), and saves per-run metrics
to results/ddc_diagnostic.csv.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from robpy.outliers import DDC
from robpy.pca import ROBPCA
from robpy.univariate.onestep_m import HuberOneStepM, OneStepWrapping
from sklearn.decomposition import PCA

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metrics import largest_principal_angle  # noqa: E402
from scenarios.paper_setting import SEED_BASE, covariance  # noqa: E402

RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe")
RLIB = os.environ.get("RLIB", str(Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "win-library" / "4.6"))
OUT_CSV = ROOT / "results" / "ddc_diagnostic.csv"
CACHE_DIR = ROOT / "results" / ".r_ddc_cache"


class PatchedDDC(DDC):
    """RobPy DDC with the hardcoded 0.5 in _get_predicted_values replaced by self.min_correlation."""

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


def generate_with_mask(p, gamma, seed, n=100, frac=0.20):
    """Exact same RNG call order as scenarios.paper_setting.generate, also returning S and mask."""
    rng = np.random.default_rng(seed)
    S, U = covariance(p, rng)
    X = rng.multivariate_normal(np.zeros(p), S, size=n)
    mask = rng.random((n, p)) < frac
    X = X + mask * gamma * np.sqrt(np.diag(S))
    return X, U, S, mask


def flag_metrics(pred: np.ndarray, truth: np.ndarray):
    pred = pred.astype(bool)
    truth = truth.astype(bool)
    tp = int((pred & truth).sum())
    fp = int((pred & ~truth).sum())
    fn = int((~pred & truth).sum())
    prec = tp / (tp + fp) if (tp + fp) > 0 else float("nan")
    rec = tp / (tp + fn) if (tp + fn) > 0 else float("nan")
    f1 = 2 * tp / (2 * tp + fp + fn) if (2 * tp + fp + fn) > 0 else float("nan")
    return dict(n_flagged=int(pred.sum()), precision=prec, recall=rec, f1=f1)


def jaccard(a: np.ndarray, b: np.ndarray) -> float:
    a, b = a.astype(bool), b.astype(bool)
    union = int((a | b).sum())
    return float((a & b).sum() / union) if union > 0 else 1.0


def run_r_ddc(work: Path, files: list[Path]):
    shutil.copy(ROOT / "r_bridge" / "ddc_r.R", work / "ddc_r.R")
    lst = work / "list_ddc.txt"
    lst.write_text("\n".join(str(f) for f in files))
    cmd = [RSCRIPT, str(work / "ddc_r.R"), "ddc", str(lst), str(work / "out")]
    proc = subprocess.run(cmd, env={**os.environ, "RLIB": RLIB}, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"Rscript ddc_r.R failed:\n{proc.stdout}\n{proc.stderr}")


def main():
    warnings.filterwarnings("ignore")
    ap = argparse.ArgumentParser()
    ap.add_argument("--ps", nargs="+", type=int, default=[20])
    ap.add_argument("--gammas", nargs="+", type=float, default=[0.0, 2.0, 4.0, 6.0])
    ap.add_argument("--seeds", type=int, default=10)
    ap.add_argument("--skip-r", action="store_true", help="run Python variants only (e.g. if R already cached)")
    ap.add_argument("--r-only", action="store_true", help="only export CSVs and run R cellWise::DDC")
    a = ap.parse_args()

    work = Path(tempfile.gettempdir()) / "hdda_ddc_diag"
    (work / "in").mkdir(parents=True, exist_ok=True)
    (work / "out").mkdir(exist_ok=True)

    datasets = []
    files = []
    for p in a.ps:
        for g in a.gammas:
            for s in range(a.seeds):
                seed = SEED_BASE + s
                X, U, S, mask = generate_with_mask(p, g, seed)
                fx = work / "in" / f"X_p{p}_g{g:g}_s{seed}.csv"
                if not fx.exists():
                    np.savetxt(fx, X, delimiter=",", fmt="%.17g")
                datasets.append((p, g, seed, X, U, S, mask, fx))
                files.append(fx)

    if not a.skip_r:
        print(f"Running R cellWise::DDC on {len(files)} datasets...", flush=True)
        run_r_ddc(work, files)
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        for f in (work / "out").iterdir():
            shutil.copy2(f, CACHE_DIR / f.name)
        print(f"R cellWise::DDC done; cached in {CACHE_DIR}", flush=True)
    if a.r_only:
        return

    variants = [
        ("RobPy DDC (default)", lambda: DDC()),
        ("RobPy DDC (OneStepWrapping)", lambda: DDC(scale_estimator=OneStepWrapping())),
        ("RobPy DDC (HuberOneStepM)", lambda: DDC(scale_estimator=HuberOneStepM())),
        ("RobPy DDC (min_corr=0.3, unpatched)", lambda: DDC(min_correlation=0.3)),
        ("RobPy DDC (OneStepWrapping + patched min_corr=0.3)", lambda: PatchedDDC(min_correlation=0.3, scale_estimator=OneStepWrapping())),
        ("RobPy DDC (default + chi2=0.95)", lambda: DDC(chi2_quantile=0.95)),
    ]

    rows = []
    for p, g, seed, X, U, S, mask, fx in datasets:
        true_std = np.sqrt(np.diag(S))
        stem = fx.stem
        r_ximp = np.loadtxt(CACHE_DIR / f"{stem}_ddc_ximp.csv", delimiter=",")
        r_flags = np.loadtxt(CACHE_DIR / f"{stem}_ddc_flags.csv", delimiter=",") > 0.5
        r_scale = np.loadtxt(CACHE_DIR / f"{stem}_ddc_scale.txt")
        r_time = float((CACHE_DIR / f"{stem}_ddc.time").read_text())

        V_r_robpca = ROBPCA(n_components=2, random_seed=0).fit(r_ximp).components_[:, :2]
        V_r_pca = PCA(n_components=2).fit(r_ximp).components_.T
        fm_r = flag_metrics(r_flags, mask) if g > 0 else dict(n_flagged=int(r_flags.sum()), precision=float("nan"), recall=float("nan"), f1=float("nan"))
        rows.append(dict(
            variant="R cellWise::DDC", p=p, gamma=g, seed=seed,
            angle_robpca_vs_U=largest_principal_angle(V_r_robpca, U),
            angle_pca_vs_U=largest_principal_angle(V_r_pca, U),
            angle_vs_R_ddc_robpca=0.0,
            scale_ratio_med=float(np.median(r_scale / true_std)),
            jaccard_vs_R_flags=1.0,
            seconds=round(r_time, 3),
            **fm_r,
        ))

        df = pd.DataFrame(X)
        for vname, factory in variants:
            t0 = time.perf_counter()
            est = factory().fit(df)
            imp = est.impute(df, impute_outliers=True).to_numpy()
            elapsed = time.perf_counter() - t0
            flags = est.cellwise_outliers_
            V_robpca = ROBPCA(n_components=2, random_seed=0).fit(imp).components_[:, :2]
            V_pca = PCA(n_components=2).fit(imp).components_.T
            fm = flag_metrics(flags, mask) if g > 0 else dict(n_flagged=int(flags.sum()), precision=float("nan"), recall=float("nan"), f1=float("nan"))
            rows.append(dict(
                variant=vname, p=p, gamma=g, seed=seed,
                angle_robpca_vs_U=largest_principal_angle(V_robpca, U),
                angle_pca_vs_U=largest_principal_angle(V_pca, U),
                angle_vs_R_ddc_robpca=largest_principal_angle(V_robpca, V_r_robpca),
                scale_ratio_med=float(np.median(np.asarray(est.scale_) / true_std)),
                jaccard_vs_R_flags=jaccard(flags, r_flags),
                seconds=round(elapsed, 3),
                **fm,
            ))

    res = pd.DataFrame(rows)
    res.to_csv(OUT_CSV, index=False)
    grp = res.groupby(["p", "gamma", "variant"]).agg(
        ang_robpca=("angle_robpca_vs_U", "median"),
        ang_pca=("angle_pca_vs_U", "median"),
        ang_vs_R=("angle_vs_R_ddc_robpca", "median"),
        scale_ratio=("scale_ratio_med", "median"),
        prec=("precision", "median"),
        rec=("recall", "median"),
        f1=("f1", "median"),
        jacc_R=("jaccard_vs_R_flags", "median"),
        flagged=("n_flagged", "median"),
    ).reset_index()
    print(grp.round(3).to_string(index=False))


if __name__ == "__main__":
    main()

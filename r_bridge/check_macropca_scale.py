"""Check sensitivity of R cellWise::MacroPCA to scale=FALSE vs scale=TRUE (REVIEW.md item D1).

Runs MacroPCA with both scale=FALSE (used in main benchmark because the true subspace U is
defined on unscaled covariance Sigma) and scale=TRUE (cellWise default) on the same synthetic
datasets via Rscript + CSV, saving per-run angles vs U, pairwise angle between scale=FALSE and
scale=TRUE subspaces, and cellwise flagging precision/recall/F1 to results/macropca_scale_check.csv.
"""
import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metrics import largest_principal_angle  # noqa: E402
from scenarios.paper_setting import SEED_BASE, covariance  # noqa: E402

RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe")
RLIB = os.environ.get("RLIB", str(Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "win-library" / "4.6"))
OUT_CSV = ROOT / "results" / "macropca_scale_check.csv"
CACHE_DIR = ROOT / "results" / ".r_macropca_scale_cache"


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


def run_r_parallel(work: Path, files: list[Path], do_scale: bool, n_procs: int):
    shutil.copy(ROOT / "r_bridge" / "ddc_r.R", work / "ddc_r.R")
    flag_str = "TRUE" if do_scale else "FALSE"
    chunks = [files[i::n_procs] for i in range(n_procs)]
    procs = []
    for i, ch in enumerate(c for c in chunks if c):
        lst = work / f"list_mp_{flag_str}_{i}.txt"
        lst.write_text("\n".join(str(f) for f in ch))
        cmd = [RSCRIPT, str(work / "ddc_r.R"), "macropca_scale", str(lst), str(work / "out"), flag_str]
        procs.append(subprocess.Popen(cmd, env={**os.environ, "RLIB": RLIB},
                                      stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True))
    for pr in procs:
        log = pr.communicate()[0]
        if pr.returncode != 0:
            raise RuntimeError(f"Rscript macropca_scale ({flag_str}) failed:\n{log[-2000:]}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ps", nargs="+", type=int, default=[20, 200])
    ap.add_argument("--gammas", nargs="+", type=float, default=[0.0, 2.0, 4.0, 6.0])
    ap.add_argument("--seeds", type=int, default=25)
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--r-only", action="store_true")
    ap.add_argument("--skip-r", action="store_true")
    a = ap.parse_args()

    work = Path(tempfile.gettempdir()) / "hdda_macropca_scale"
    (work / "in").mkdir(parents=True, exist_ok=True)
    (work / "out").mkdir(exist_ok=True)

    datasets, files = [], []
    for p in a.ps:
        for g in a.gammas:
            for s in range(a.seeds):
                seed = SEED_BASE + s
                X, U, mask = generate_with_mask(p, g, seed)
                fx = work / "in" / f"X_p{p}_g{g:g}_s{seed}.csv"
                if not fx.exists():
                    np.savetxt(fx, X, delimiter=",", fmt="%.17g")
                datasets.append((p, g, seed, U, mask, fx))
                files.append(fx)

    if not a.skip_r:
        for do_scale in (False, True):
            print(f"Running R MacroPCA (scale={do_scale}) on {len(files)} datasets...", flush=True)
            run_r_parallel(work, files, do_scale, a.procs)
        CACHE_DIR.mkdir(parents=True, exist_ok=True)
        for f in (work / "out").iterdir():
            shutil.copy2(f, CACHE_DIR / f.name)
        print(f"Done; cached in {CACHE_DIR}", flush=True)
    if a.r_only:
        return

    rows = []
    for p, g, seed, U, mask, fx in datasets:
        stem = fx.stem
        Vf = np.loadtxt(CACHE_DIR / f"{stem}_macropca_scaleF.csv", delimiter=",", ndmin=2)
        Vt = np.loadtxt(CACHE_DIR / f"{stem}_macropca_scaleT.csv", delimiter=",", ndmin=2)
        Ff = np.loadtxt(CACHE_DIR / f"{stem}_macropca_scaleF_flags.csv", delimiter=",") > 0.5
        Ft = np.loadtxt(CACHE_DIR / f"{stem}_macropca_scaleT_flags.csv", delimiter=",") > 0.5
        ang_ft = largest_principal_angle(Vf, Vt)
        for tag, V, F in (("scale=FALSE", Vf, Ff), ("scale=TRUE", Vt, Ft)):
            fm = flag_metrics(F, mask) if g > 0 else dict(n_flagged=int(F.sum()), precision=float("nan"), recall=float("nan"), f1=float("nan"))
            rows.append(dict(
                setting=tag, p=p, gamma=g, seed=seed,
                angle_vs_U=largest_principal_angle(V, U),
                angle_scaleF_vs_scaleT=ang_ft,
                **fm,
            ))

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    grp = df.groupby(["p", "gamma", "setting"]).agg(
        med_angle=("angle_vs_U", "median"),
        q25=("angle_vs_U", lambda s: s.quantile(0.25)),
        q75=("angle_vs_U", lambda s: s.quantile(0.75)),
        med_F_vs_T=("angle_scaleF_vs_scaleT", "median"),
        prec=("precision", "median"),
        rec=("recall", "median"),
        f1=("f1", "median"),
    ).reset_index()
    print(grp.round(2).to_string(index=False))


if __name__ == "__main__":
    main()

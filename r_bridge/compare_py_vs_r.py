"""Direct pairwise comparison of Python robust-PCA methods against R references (MacroPCA & cellPCA).

Step 1 deliverable: compares estimated 2-D subspaces on the EXACT same 200 synthetic datasets
(p in {20, 200}, gamma in {0, 2, 4, 6}, seeds 1000..1024), measuring both angle to ground-truth U
and direct pairwise largest principal angle angle(V_Python, V_R).

Usage:
    # 1) Generate & cache R reference loadings (requires R + cellWise/RobStatTM/rrcov):
    python r_bridge/compare_py_vs_r.py --r-only --seeds 25

    # 2) Fit Python methods (cached in results/.py_loadings_cache/) and compare vs R:
    python r_bridge/compare_py_vs_r.py --skip-r --seeds 25
"""
import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import argparse
from functools import lru_cache
from hashlib import sha256
from importlib.metadata import version, PackageNotFoundError
import shutil
import subprocess
import sys
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metrics import largest_principal_angle  # noqa: E402
from scenarios.paper_setting import SEED_BASE, generate  # noqa: E402

RSCRIPT = os.environ.get("RSCRIPT", shutil.which("Rscript") or r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe")
RLIB = os.environ.get("RLIB", str(Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "win-library" / "4.6"))
CELLPCA_CODE = ROOT / "vendor" / "r_cellpca_download" / "extracted" / "cellPCA_R_code_and_example_script" / "cellPCA_code.R"

R_CACHE = ROOT / "results" / ".r_loadings_cache"
PY_CACHE = ROOT / "results" / ".py_loadings_cache"
RAW_OUT = ROOT / "results" / "py_vs_r_angles_raw.csv"
SUM_OUT = ROOT / "results" / "py_vs_r_summary.csv"

R_METHODS = {
    "macropca": "R cellWise::MacroPCA (reference)",
    "cellpca": "R cellPCA, authors' code (reference)",
}


@lru_cache(maxsize=1)
def implementation_digest():
    h = sha256()
    for path in [*sorted((ROOT / "adapters").glob("*.py")), ROOT / "r_bridge/fit_r.R", CELLPCA_CODE]:
        if path.exists():
            h.update(path.read_bytes())
    for name in ("numpy", "scipy", "scikit-learn", "robpy", "robustcov", "fbpca"):
        try:
            h.update(f"{name}={version(name)}".encode())
        except PackageNotFoundError:
            h.update(f"{name}=missing".encode())
    return h.digest()


@lru_cache(maxsize=512)
def key_of(p: int, g: float, seed: int) -> str:
    X, U = generate(p, g, seed)
    h = sha256(implementation_digest())
    h.update(X.tobytes())
    h.update(U.tobytes())
    return f"p{p}_g{g:g}_s{seed}_{h.hexdigest()[:24]}"


def run_r_cache(ps, gammas, seeds, n_procs):
    R_CACHE.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.gettempdir()) / "hdda_py_vs_r"
    (work / "in").mkdir(parents=True, exist_ok=True)
    (work / "out").mkdir(exist_ok=True)
    shutil.copy(ROOT / "r_bridge" / "fit_r.R", work / "fit_r.R")
    shutil.copy(CELLPCA_CODE, work / "cellPCA_code.R")

    jobs = []
    for g in gammas:
        for p in ps:
            for s in range(seeds):
                seed = SEED_BASE + s
                k = key_of(p, g, seed)
                fx = work / "in" / f"X_{k}.csv"
                if not fx.exists():
                    X, _ = generate(p, g, seed)
                    np.savetxt(fx, X, delimiter=",", fmt="%.17g")
                jobs.append((p, g, seed, k, fx))

    for r_key in ("macropca", "cellpca"):
        npz_path = R_CACHE / f"r_{r_key}_loadings.npz"
        existing = dict(np.load(npz_path)) if npz_path.exists() else {}
        todo_files = [fx for (_, _, _, k, fx) in jobs if k not in existing]
        print(f"R {r_key}: {len(todo_files)} to run ({len(existing)} cached)", flush=True)
        if todo_files:
            chunks = [todo_files[i::n_procs] for i in range(n_procs)]
            procs = []
            for i, ch in enumerate(c for c in chunks if c):
                lst = work / f"list_{r_key}_{i}.txt"
                lst.write_text("\n".join(str(f) for f in ch))
                cmd = [RSCRIPT, str(work / "fit_r.R"), r_key, str(lst), str(work / "out")]
                if r_key == "cellpca":
                    cmd.append(str(work / "cellPCA_code.R"))
                procs.append(subprocess.Popen(cmd, env={**os.environ, "RLIB": RLIB},
                                              stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True))
            for pr in procs:
                log = pr.communicate()[0]
                if pr.returncode != 0:
                    raise RuntimeError(f"Rscript {r_key} failed:\n{log[-2000:]}")
            for _, _, _, k, fx in jobs:
                if k in existing:
                    continue
                out_csv = work / "out" / f"{fx.stem}_{r_key}.csv"
                if not out_csv.exists():
                    err = out_csv.with_suffix(".err")
                    raise RuntimeError(f"Missing R output {out_csv}: {err.read_text() if err.exists() else 'no err'}")
                existing[k] = np.loadtxt(out_csv, delimiter=",", ndmin=2)
            np.savez_compressed(npz_path, **existing)
            print(f"Saved {len(existing)} loadings to {npz_path}", flush=True)


def _fit_one_py(short_name: str, full_name: str, p: int, g: float, seed: int):
    warnings.filterwarnings("ignore")
    from adapters import REGISTRY
    X, _ = generate(p, g, seed)
    t0 = time.perf_counter()
    V = REGISTRY[full_name](X, 2)
    sec = round(time.perf_counter() - t0, 3)
    return short_name, key_of(p, g, seed), np.asarray(V, dtype=np.float64), sec


def run_py_cache(methods, ps, gammas, seeds, workers):
    from adapters import SHORT
    PY_CACHE.mkdir(parents=True, exist_ok=True)
    cached = {}
    times = {}
    todo = []
    for m in methods:
        npz_path = PY_CACHE / f"py_{m}_loadings.npz"
        t_path = PY_CACHE / f"py_{m}_times.npz"
        cached[m] = dict(np.load(npz_path)) if npz_path.exists() else {}
        times[m] = dict(np.load(t_path)) if t_path.exists() else {}
        for g in gammas:
            for p in ps:
                for s in range(seeds):
                    seed = SEED_BASE + s
                    k = key_of(p, g, seed)
                    if k not in cached[m] or k not in times[m]:
                        todo.append((m, SHORT[m], p, g, seed))

    print(f"Python loadings to compute: {len(todo)} (workers={workers})", flush=True)
    if todo:
        with ProcessPoolExecutor(workers) as ex:
            futs = [ex.submit(_fit_one_py, *job) for job in todo]
            for idx, fut in enumerate(as_completed(futs), 1):
                m, k, V, sec = fut.result()
                cached[m][k] = V
                times[m][k] = np.array(sec, dtype=np.float64)
                if idx % 50 == 0 or idx == len(todo):
                    print(f"  {idx}/{len(todo)} done", flush=True)
        for m in methods:
            np.savez_compressed(PY_CACHE / f"py_{m}_loadings.npz", **cached[m])
            np.savez_compressed(PY_CACHE / f"py_{m}_times.npz", **times[m])
    return cached, times


def main():
    from adapters import SHORT
    ap = argparse.ArgumentParser()
    ap.add_argument("--methods", nargs="+", default=["pca", "pcp", "robpca", "spca", "ddc", "cellpca"],
                    choices=list(SHORT))
    ap.add_argument("--ps", nargs="+", type=int, default=[20, 200])
    ap.add_argument("--gammas", nargs="+", type=float, default=[0.0, 2.0, 4.0, 6.0])
    ap.add_argument("--seeds", type=int, default=25)
    ap.add_argument("--procs", type=int, default=6)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 2))
    ap.add_argument("--r-only", action="store_true")
    ap.add_argument("--skip-r", action="store_true")
    a = ap.parse_args()

    if not a.skip_r:
        run_r_cache(a.ps, a.gammas, a.seeds, a.procs)
    if a.r_only:
        return

    r_loadings = {rk: dict(np.load(R_CACHE / f"r_{rk}_loadings.npz")) for rk in R_METHODS}
    py_loadings, py_times = run_py_cache(a.methods, a.ps, a.gammas, a.seeds, a.workers)

    rows = []
    # Also compare R cellPCA vs R MacroPCA directly as an inter-reference baseline
    for g in a.gammas:
        for p in a.ps:
            for s in range(a.seeds):
                seed = SEED_BASE + s
                k = key_of(p, g, seed)
                _, U = generate(p, g, seed)
                r_ang_U = {rk: largest_principal_angle(r_loadings[rk][k], U) for rk in R_METHODS}

                # Inter-reference: R MacroPCA vs R cellPCA
                rows.append(dict(
                    python_method=R_METHODS["macropca"],
                    r_method=R_METHODS["cellpca"],
                    p=p, gamma=g, seed=seed,
                    angle_py_vs_U=r_ang_U["macropca"],
                    angle_r_vs_U=r_ang_U["cellpca"],
                    angle_py_vs_r=largest_principal_angle(r_loadings["macropca"][k], r_loadings["cellpca"][k]),
                    diff_vs_U=r_ang_U["macropca"] - r_ang_U["cellpca"],
                    py_seconds=float("nan"),
                ))

                for m in a.methods:
                    V_py = py_loadings[m][k]
                    ang_py_U = largest_principal_angle(V_py, U)
                    sec = float(py_times[m][k])
                    for rk, r_name in R_METHODS.items():
                        rows.append(dict(
                            python_method=SHORT[m],
                            r_method=r_name,
                            p=p, gamma=g, seed=seed,
                            angle_py_vs_U=ang_py_U,
                            angle_r_vs_U=r_ang_U[rk],
                            angle_py_vs_r=largest_principal_angle(V_py, r_loadings[rk][k]),
                            diff_vs_U=ang_py_U - r_ang_U[rk],
                            py_seconds=sec,
                        ))

    df = pd.DataFrame(rows)
    df.to_csv(RAW_OUT, index=False)

    summary = df.groupby(["p", "gamma", "r_method", "python_method"]).agg(
        med_py_vs_U=("angle_py_vs_U", "median"),
        med_r_vs_U=("angle_r_vs_U", "median"),
        med_py_vs_r=("angle_py_vs_r", "median"),
        q25_py_vs_r=("angle_py_vs_r", lambda x: x.quantile(0.25)),
        q75_py_vs_r=("angle_py_vs_r", lambda x: x.quantile(0.75)),
        max_py_vs_r=("angle_py_vs_r", "max"),
        pass_5deg=("angle_py_vs_r", lambda x: float((x <= 5.0).mean())),
        pass_10deg=("angle_py_vs_r", lambda x: float((x <= 10.0).mean())),
        med_seconds=("py_seconds", "median"),
        n_runs=("seed", "size"),
    ).reset_index()
    summary.round(3).to_csv(SUM_OUT, index=False)
    print(f"\nSaved {len(df)} raw rows -> {RAW_OUT}")
    print(f"Saved {len(summary)} summary rows -> {SUM_OUT}\n")
    print(summary[summary.r_method == R_METHODS["cellpca"]].round(2).to_string(index=False))


if __name__ == "__main__":
    main()

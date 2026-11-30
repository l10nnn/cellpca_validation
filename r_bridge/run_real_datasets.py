"""Run Step 2 validation on real datasets: TopGear, Glass, and Golub.

Compares 7 Python methods against R references (cellWise::MacroPCA and authors' cellPCA)
on BIT-FOR-BIT IDENTICAL real matrices exported by r_bridge/export_real_data.py.

Usage:
    # 1) Run R references (needs R + cellWise/RobStatTM/rrcov):
    python r_bridge/run_real_datasets.py --r-only

    # 2) Run Python methods in isolated subprocesses with timeout and compare vs R:
    python r_bridge/run_real_datasets.py --skip-r
"""
import argparse
import json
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

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from metrics import largest_principal_angle  # noqa: E402

DATA_DIR = ROOT / "data"
R_CACHE = ROOT / "results" / ".r_real_cache"
PY_CACHE = ROOT / "results" / ".py_real_cache"
OUT_CSV = ROOT / "results" / "real_datasets_summary.csv"
TOPGEAR_AUDIT_CSV = ROOT / "results" / "topgear_flagged_comparison.csv"

RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe")
RLIB = os.environ.get("RLIB", str(Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "win-library" / "4.6"))
CELLPCA_CODE = ROOT / "vendor" / "r_cellpca_download" / "extracted" / "cellPCA_R_code_and_example_script" / "cellPCA_code.R"

# (dataset_id, filename, has_header_rownames, q, run_r_cellpca, r_timeout_s)
DATASETS = [
    ("topgear_scaled_na", "topgear_scaled_na.csv", True, 2, True, 120),
    ("topgear_cc_scaled", "topgear_cc_scaled.csv", True, 2, True, 120),
    ("glass_raw", "glass_raw.csv", False, 4, True, 180),
    ("glass_clean", "glass_clean.csv", False, 4, True, 180),
    ("golub_top500", "golub_top500.csv", False, 2, True, 180),
    ("golub_full", "golub_full.csv", False, 2, True, 180),
]

PY_METHODS = [
    ("pca", "PCA (scikit-learn)"),
    ("pcp", "PCP (dfm/pcp)"),
    ("robpca", "ROBPCA (RobPy)"),
    ("spca", "Spherical PCA (RobPy)"),
    ("ddc_default", "DDC->ROBPCA (RobPy default)"),
    ("ddc_wrap", "DDC(OneStepWrapping)->ROBPCA (RobPy)"),
    ("cellpca", "CellPCA (robustcov 0.2.1)"),
]


def load_dataset(filename: str, has_hdr: bool):
    p = DATA_DIR / filename
    if has_hdr:
        df = pd.read_csv(p, index_col=0)
        return df.to_numpy(dtype=np.float64), list(df.index), list(df.columns)
    X = np.loadtxt(p, delimiter=",", ndmin=2)
    return X, [f"row_{i}" for i in range(X.shape[0])], [f"col_{j}" for j in range(X.shape[1])]


def flag_overlap(a: np.ndarray | None, b: np.ndarray | None, valid_mask: np.ndarray | None = None):
    if a is None or b is None:
        return dict(jaccard=float("nan"), f1=float("nan"))
    a = a.astype(bool)
    b = b.astype(bool)
    if valid_mask is not None:
        a = a & valid_mask
        b = b & valid_mask
    inter = int((a & b).sum())
    union = int((a | b).sum())
    sa, sb = int(a.sum()), int(b.sum())
    jacc = inter / union if union > 0 else 1.0
    f1 = 2 * inter / (sa + sb) if (sa + sb) > 0 else 1.0
    return dict(jaccard=jacc, f1=f1)


def run_r_references(only_datasets=None):
    R_CACHE.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.gettempdir()) / "hdda_real_r"
    (work / "in").mkdir(parents=True, exist_ok=True)
    (work / "out").mkdir(exist_ok=True)
    shutil.copy(ROOT / "r_bridge" / "fit_real_r.R", work / "fit_real_r.R")
    shutil.copy(CELLPCA_CODE, work / "cellPCA_code.R")

    for ds_id, fname, has_hdr, q, run_cellpca, timeout_s in DATASETS:
        if only_datasets and ds_id not in only_datasets:
            continue
        src = DATA_DIR / fname
        dst = work / "in" / fname
        shutil.copy2(src, dst)

        for r_meth in ("macropca", "cellpca"):
            if r_meth == "cellpca" and not run_cellpca:
                continue
            prefix = work / "out" / f"{ds_id}_{r_meth}"
            cmd = [RSCRIPT, str(work / "fit_real_r.R"), str(dst), "1" if has_hdr else "0", str(q), r_meth, str(prefix)]
            if r_meth == "cellpca":
                cmd.append(str(work / "cellPCA_code.R"))
            print(f"R {ds_id} / {r_meth} (timeout={timeout_s}s)...", flush=True)
            t0 = time.perf_counter()
            try:
                proc = subprocess.run(cmd, env={**os.environ, "RLIB": RLIB},
                                      capture_output=True, text=True, timeout=timeout_s)
                if proc.stdout.strip():
                    print(" ", proc.stdout.strip(), flush=True)
                if proc.returncode != 0 and not (prefix.with_suffix(".err")).exists():
                    (Path(f"{prefix}.err")).write_text((proc.stderr or proc.stdout)[-500:])
            except subprocess.TimeoutExpired:
                sec = round(time.perf_counter() - t0, 2)
                Path(f"{prefix}.err").write_text(f"timeout (>{timeout_s}s)")
                Path(f"{prefix}_meta.txt").write_text(f"seconds={sec}\n")
                print(f"  TIMEOUT after {sec}s", flush=True)

            # Clean stale cached files for this job, then copy fresh outputs into R_CACHE
            for old in R_CACHE.glob(f"{ds_id}_{r_meth}*"):
                old.unlink()
            for f in (work / "out").glob(f"{ds_id}_{r_meth}*"):
                shutil.copy2(f, R_CACHE / f.name)


def run_one_py_worker(ds_id: str, fname: str, has_hdr: bool, q: int, meth_key: str, out_npz: Path):
    """Executed inside an isolated worker subprocess so timeouts cleanly abort slow pure-Python loops."""
    warnings.filterwarnings("ignore")
    X, _, _ = load_dataset(fname, has_hdr)
    p = X.shape[1]
    flags = None
    # Import libraries BEFORE starting the fit timer so timing is apples-to-apples with R's fit_real_r.R
    if meth_key == "pca":
        from adapters.pca import pca as _fn
    elif meth_key == "pcp":
        from adapters.pcp_dfm import pcp_dfm as _fn
    elif meth_key == "robpca":
        from adapters.robpca import robpca as _fn
    elif meth_key == "spca":
        from adapters.spherical_pca import spherical_pca as _fn
    elif meth_key in ("ddc_default", "ddc_wrap"):
        from robpy.outliers import DDC
        from robpy.pca import ROBPCA
        from robpy.univariate.onestep_m import OneStepWrapping
    elif meth_key == "cellpca":
        import robustcov as rc
    else:
        raise ValueError(f"Unknown method {meth_key}")

    t0 = time.perf_counter()
    try:
        if meth_key in ("pca", "pcp", "robpca", "spca"):
            V = _fn(X, q)
        elif meth_key == "ddc_default":
            df = pd.DataFrame(X)
            est = DDC().fit(df)
            flags = np.asarray(est.cellwise_outliers_, dtype=np.uint8)
            imp = est.impute(df, impute_outliers=True).to_numpy()
            V = ROBPCA(n_components=q, random_seed=0).fit(imp).components_[:, :q]
        elif meth_key == "ddc_wrap":
            df = pd.DataFrame(X)
            est = DDC(scale_estimator=OneStepWrapping()).fit(df)
            flags = np.asarray(est.cellwise_outliers_, dtype=np.uint8)
            imp = est.impute(df, impute_outliers=True).to_numpy()
            V = ROBPCA(n_components=q, random_seed=0).fit(imp).components_[:, :q]
        elif meth_key == "cellpca":
            m = rc.CellPCA(n_components=q).fit(X)
            C = np.asarray(m.components_)
            V = (C.T if C.shape[1] == p else C)[:, :q]
            flags = np.asarray(m.cell_outlier_mask_, dtype=np.uint8)
        sec = round(time.perf_counter() - t0, 4)
        V = np.asarray(V, dtype=np.float64)
        if V.shape != (p, q) or not np.isfinite(V).all():
            raise RuntimeError(f"Invalid loadings shape={V.shape} finite={np.isfinite(V).all()}")
        payload = dict(V=V, seconds=np.array(sec), status=np.array("ok"))
        if flags is not None:
            payload["flags"] = flags
        np.savez_compressed(out_npz, **payload)
    except Exception as e:
        sec = round(time.perf_counter() - t0, 4)
        msg = f"error: {type(e).__name__}: {e}".replace("\n", " ")[:240]
        np.savez_compressed(out_npz, seconds=np.array(sec), status=np.array(msg))


def load_r_result(ds_id: str, r_meth: str):
    prefix = R_CACHE / f"{ds_id}_{r_meth}"
    meta = {}
    meta_f = Path(f"{prefix}_meta.txt")
    if meta_f.exists():
        for line in meta_f.read_text().splitlines():
            if "=" in line:
                k, v = line.split("=", 1)
                meta[k.strip()] = v.strip()
    err_f = Path(f"{prefix}.err")
    load_f = Path(f"{prefix}_loadings.csv")
    flag_f = Path(f"{prefix}_flags.csv")
    if load_f.exists():
        V = np.loadtxt(load_f, delimiter=",", ndmin=2)
        flags = np.loadtxt(flag_f, delimiter=",", ndmin=2) > 0.5 if flag_f.exists() else None
        return dict(status="ok", V=V, flags=flags, seconds=float(meta.get("seconds", "nan")),
                    n_dropped=int(meta.get("n_dropped", "0")))
    err = err_f.read_text().strip().replace("\n", " ")[:240] if err_f.exists() else "not run"
    return dict(status=err if err.startswith("timeout") else f"error: {err}",
                V=None, flags=None, seconds=float(meta.get("seconds", "nan")), n_dropped=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--r-only", action="store_true")
    ap.add_argument("--skip-r", action="store_true")
    ap.add_argument("--reuse-timeouts", action="store_true")
    ap.add_argument("--datasets", nargs="+", default=None)
    ap.add_argument("--py-timeout", type=int, default=120)
    ap.add_argument("--worker", nargs=5, help=argparse.SUPPRESS)
    a = ap.parse_args()

    if a.worker:
        ds_id, fname, has_hdr_s, q_s, meth_key = a.worker
        out_npz = PY_CACHE / f"{ds_id}_{meth_key}.npz"
        PY_CACHE.mkdir(parents=True, exist_ok=True)
        run_one_py_worker(ds_id, fname, has_hdr_s == "1", int(q_s), meth_key, out_npz)
        return

    if not a.skip_r:
        run_r_references(only_datasets=a.datasets)
    if a.r_only:
        return

    PY_CACHE.mkdir(parents=True, exist_ok=True)
    rows = []
    topgear_flags_map = {}

    for ds_id, fname, has_hdr, q, _, _ in DATASETS:
        X, row_names, col_names = load_dataset(fname, has_hdr)
        n, p = X.shape
        n_na = int(np.isnan(X).sum())
        valid_mask = np.isfinite(X)

        r_mp = load_r_result(ds_id, "macropca")
        r_cp = load_r_result(ds_id, "cellpca")

        # Record both R references first
        for r_label, r_res in (("R cellWise::MacroPCA (reference)", r_mp),
                               ("R cellPCA, authors' code (reference)", r_cp)):
            ang_cp = largest_principal_angle(r_res["V"], r_cp["V"]) if (r_res["V"] is not None and r_cp["V"] is not None) else float("nan")
            ang_mp = largest_principal_angle(r_res["V"], r_mp["V"]) if (r_res["V"] is not None and r_mp["V"] is not None) else float("nan")
            ov_mp = flag_overlap(r_res["flags"], r_mp["flags"], valid_mask)
            ov_cp = flag_overlap(r_res["flags"], r_cp["flags"], valid_mask)
            nf = int((r_res["flags"] & valid_mask).sum()) if r_res["flags"] is not None else float("nan")
            rows.append(dict(
                dataset=ds_id, n=n, p=p, q=q, n_na=n_na, method=r_label,
                status=r_res["status"], seconds=round(r_res["seconds"], 3),
                angle_vs_R_cellPCA=round(ang_cp, 2) if np.isfinite(ang_cp) else float("nan"),
                angle_vs_R_MacroPCA=round(ang_mp, 2) if np.isfinite(ang_mp) else float("nan"),
                n_flagged=nf,
                frac_flagged=round(nf / int(valid_mask.sum()), 4) if np.isfinite(nf) else float("nan"),
                jacc_vs_R_MacroPCA=round(ov_mp["jaccard"], 3) if np.isfinite(ov_mp["jaccard"]) else float("nan"),
                f1_vs_R_MacroPCA=round(ov_mp["f1"], 3) if np.isfinite(ov_mp["f1"]) else float("nan"),
                jacc_vs_R_cellPCA=round(ov_cp["jaccard"], 3) if np.isfinite(ov_cp["jaccard"]) else float("nan"),
                f1_vs_R_cellPCA=round(ov_cp["f1"], 3) if np.isfinite(ov_cp["f1"]) else float("nan"),
            ))
            if ds_id == "topgear_scaled_na" and r_res["flags"] is not None:
                topgear_flags_map[r_label] = r_res["flags"]

        # Run each Python method in an isolated subprocess with strict timeout
        for m_key, m_label in PY_METHODS:
            out_npz = PY_CACHE / f"{ds_id}_{m_key}.npz"
            skip_run = False
            if a.reuse_timeouts and out_npz.exists():
                with np.load(out_npz, allow_pickle=False) as z0:
                    if str(z0["status"].item()).startswith("timeout"):
                        skip_run = True
            if not skip_run:
                if out_npz.exists():
                    out_npz.unlink()
                print(f"PY {ds_id} ({n}x{p}) / {m_label}...", flush=True)
                t0 = time.perf_counter()
                cmd = [sys.executable, str(Path(__file__).resolve()), "--worker",
                       ds_id, fname, "1" if has_hdr else "0", str(q), m_key]
                try:
                    subprocess.run(cmd, check=False, timeout=a.py_timeout)
                except subprocess.TimeoutExpired:
                    sec = round(time.perf_counter() - t0, 2)
                    np.savez_compressed(out_npz, seconds=np.array(sec), status=np.array(f"timeout (>{a.py_timeout}s)"))

            if out_npz.exists():
                with np.load(out_npz, allow_pickle=False) as z:
                    status = str(z["status"].item())
                    sec = float(z["seconds"].item())
                    V = z["V"].copy() if "V" in z else None
                    flags = (z["flags"] > 0).copy() if "flags" in z else None
            else:
                status, sec, V, flags = "error: worker crashed without output", round(time.perf_counter() - t0, 2), None, None

            ang_cp = largest_principal_angle(V, r_cp["V"]) if (V is not None and r_cp["V"] is not None) else float("nan")
            ang_mp = largest_principal_angle(V, r_mp["V"]) if (V is not None and r_mp["V"] is not None) else float("nan")
            ov_mp = flag_overlap(flags, r_mp["flags"], valid_mask)
            ov_cp = flag_overlap(flags, r_cp["flags"], valid_mask)
            nf = int((flags & valid_mask).sum()) if flags is not None else float("nan")
            print(f"  -> {status} ({sec:.2f}s) | vs R cellPCA={ang_cp:.2f} deg, vs R MacroPCA={ang_mp:.2f} deg, flagged={nf}", flush=True)

            rows.append(dict(
                dataset=ds_id, n=n, p=p, q=q, n_na=n_na, method=m_label,
                status=status, seconds=round(sec, 3),
                angle_vs_R_cellPCA=round(ang_cp, 2) if np.isfinite(ang_cp) else float("nan"),
                angle_vs_R_MacroPCA=round(ang_mp, 2) if np.isfinite(ang_mp) else float("nan"),
                n_flagged=nf,
                frac_flagged=round(nf / int(valid_mask.sum()), 4) if np.isfinite(nf) else float("nan"),
                jacc_vs_R_MacroPCA=round(ov_mp["jaccard"], 3) if np.isfinite(ov_mp["jaccard"]) else float("nan"),
                f1_vs_R_MacroPCA=round(ov_mp["f1"], 3) if np.isfinite(ov_mp["f1"]) else float("nan"),
                jacc_vs_R_cellPCA=round(ov_cp["jaccard"], 3) if np.isfinite(ov_cp["jaccard"]) else float("nan"),
                f1_vs_R_cellPCA=round(ov_cp["f1"], 3) if np.isfinite(ov_cp["f1"]) else float("nan"),
            ))
            if ds_id == "topgear_scaled_na" and flags is not None:
                topgear_flags_map[m_label] = flags

        # Save detailed TopGear cell-flagging audit (car x feature matrix of who flagged what)
        if ds_id == "topgear_scaled_na" and topgear_flags_map:
            audit_rows = []
            methods_list = list(topgear_flags_map.keys())
            for i, car in enumerate(row_names):
                for j, feat in enumerate(col_names):
                    if not valid_mask[i, j]:
                        continue
                    votes = {m: int(topgear_flags_map[m][i, j]) for m in methods_list}
                    if sum(votes.values()) > 0:
                        audit_rows.append(dict(car=car, feature=feat, value_scaled=round(float(X[i, j]), 3),
                                               n_methods=sum(votes.values()), **votes))
            pd.DataFrame(audit_rows).sort_values(["n_methods", "car", "feature"], ascending=[False, True, True]
                                                 ).to_csv(TOPGEAR_AUDIT_CSV, index=False)

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"\nSaved {len(df)} rows -> {OUT_CSV}")
    print(df[["dataset", "method", "status", "seconds", "angle_vs_R_cellPCA", "angle_vs_R_MacroPCA",
              "n_flagged", "f1_vs_R_MacroPCA", "f1_vs_R_cellPCA"]].to_string(index=False))


if __name__ == "__main__":
    main()

"""Export all 3 real datasets (TopGear, Glass, Golub) into cellpca_validation/data/
so Python adapters and R references operate on BIT-FOR-BIT IDENTICAL matrices.

- TopGear & Glass: exported via R (robustHD::TopGear + cellWise::data_glass + checkDataSet)
- Golub: fetched from OpenML 45090 via scikit-learn fetch_openml, verified, and saved as CSV/NPZ
  (both full 72 x 7129 and top-500 highest-MAD genes 72 x 500 for R cellPCA comparison).
"""
import argparse
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation
from sklearn.datasets import fetch_openml

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RSCRIPT = os.environ.get("RSCRIPT", r"C:\Program Files\R\R-4.6.2\bin\Rscript.exe")
RLIB = os.environ.get("RLIB", str(Path(os.environ.get("LOCALAPPDATA", "")) / "R" / "win-library" / "4.6"))


def export_r_datasets():
    work = Path(tempfile.gettempdir()) / "hdda_real_export"
    work.mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "r_bridge" / "export_real_r.R", work / "export_real_r.R")
    cmd = [RSCRIPT, str(work / "export_real_r.R"), str(work / "out")]
    proc = subprocess.run(cmd, env={**os.environ, "RLIB": RLIB}, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f"export_real_r.R failed:\n{proc.stdout}\n{proc.stderr}")
    print(proc.stdout.strip(), flush=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    for f in (work / "out").iterdir():
        shutil.copy2(f, DATA_DIR / f.name)


def export_golub():
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    cache = DATA_DIR / ".openml_cache"
    cache.mkdir(parents=True, exist_ok=True)
    bunch = fetch_openml(data_id=45090, as_frame=True, data_home=str(cache))
    Xdf = bunch.data.apply(pd.to_numeric, errors="coerce")
    X = Xdf.to_numpy(dtype=np.float64)
    y = bunch.target.astype(str).to_numpy() if bunch.target is not None else None
    n_na = int(np.isnan(X).sum())
    print(f"OpenML 45090 ({bunch.details.get('name')}): shape={X.shape}, NAs={n_na}, "
          f"classes={dict(pd.Series(y).value_counts()) if y is not None else None}", flush=True)

    # Save full matrix (robustly standardized by median/MAD for scale-comparable PCA, plus raw)
    med = np.median(X, axis=0)
    mad = median_abs_deviation(X, axis=0, scale="normal")
    zero_mad = int((mad <= 1e-12).sum())
    print(f"  Golub zero/tiny MAD cols: {zero_mad}, min/med/max MAD: {mad.min():.2f}/{np.median(mad):.2f}/{mad.max():.2f}", flush=True)

    np.savez_compressed(DATA_DIR / "golub_full.npz", X=X, y=y, cols=np.array(Xdf.columns, dtype=str))
    np.savetxt(DATA_DIR / "golub_full.csv", X, delimiter=",", fmt="%.10g")

    # Top-500 highest-MAD genes (allows exact R cellPCA reference alongside R MacroPCA)
    top500 = np.argsort(mad)[::-1][:500]
    X500 = X[:, top500]
    np.savetxt(DATA_DIR / "golub_top500.csv", X500, delimiter=",", fmt="%.10g")
    np.savez_compressed(DATA_DIR / "golub_top500.npz", X=X500, idx=top500, y=y)
    print(f"  Saved golub_full ({X.shape}) and golub_top500 ({X500.shape}) in {DATA_DIR}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--skip-r", action="store_true")
    ap.add_argument("--skip-golub", action="store_true")
    a = ap.parse_args()
    if not a.skip_r:
        export_r_datasets()
    if not a.skip_golub:
        export_golub()


if __name__ == "__main__":
    main()

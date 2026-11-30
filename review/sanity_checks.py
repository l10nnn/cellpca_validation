"""Independent sanity checks for the progress-report code and results. Run from progress_report/:
    python review/sanity_checks.py
Prints PASS/FAIL per check; exit code 1 if anything fails. Takes about 1 minute (DDC at p=20 only).
"""
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
warnings.filterwarnings("ignore")

from adapters import REGISTRY  # noqa: E402
from metrics import largest_principal_angle as angle  # noqa: E402
from scenarios.paper_setting import DOMINANT_EIGENVALUES, covariance, generate  # noqa: E402

results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({detail})" if detail else ""))


# 1. Metric: known answers and invariances.
# arccos is ill-conditioned near 1, so "0 degrees" comes out as ~1e-6 deg in float64; tolerance 1e-4 deg
# is still far below the 0.01-deg precision of the reported numbers.
TOL = 1e-4
rng = np.random.default_rng(0)
U, _ = np.linalg.qr(rng.normal(size=(20, 2)))
check("angle(U, U) = 0", angle(U, U) < TOL, f"{angle(U, U):.2e} deg")
w = rng.normal(size=20)
w -= U @ (U.T @ w)  # orthogonal to span(U)
check("one direction orthogonal -> 90 deg", abs(angle(np.c_[U[:, 0], w], U) - 90) < TOL)
R = np.array([[np.cos(1), -np.sin(1)], [np.sin(1), np.cos(1)]])
check("invariant to rotation, sign flip, scaling", angle(-3.7 * U @ R, U) < TOL, f"{angle(-3.7 * U @ R, U):.2e} deg")
v = np.c_[U[:, 0], np.cos(0.3) * U[:, 1] + np.sin(0.3) * w / np.linalg.norm(w)]
check("tilt by 0.3 rad -> 17.19 deg", abs(angle(v, U) - np.degrees(0.3)) < TOL, f"{angle(v, U):.4f}")

# 2. Generator: covariance, true subspace, contamination fraction, determinism
for p in (20, 200):
    S, Ut = covariance(p, np.random.default_rng(1000))
    ev = np.sort(np.linalg.eigvalsh(S))[::-1]
    check(f"p={p}: top eigenvalues = {DOMINANT_EIGENVALUES[p]}", np.allclose(ev[:2], DOMINANT_EIGENVALUES[p]))
    check(f"p={p}: U orthonormal and spans top-2 eigenvectors",
          np.allclose(Ut.T @ Ut, np.eye(2)) and angle(np.linalg.eigh(S)[1][:, -2:], Ut) < 1e-6)
    X0, _ = generate(p, 0, 1000)
    X5, _ = generate(p, 5, 1000)
    frac = np.mean(np.abs(X5 - X0) > 1e-12)
    check(f"p={p}: share of shifted cells ~ 20%", 0.17 < frac < 0.23, f"{frac:.3f}")
    Xa, _ = generate(p, 4, 1007)
    Xb, _ = generate(p, 4, 1007)
    check(f"p={p}: same seed -> identical data", np.array_equal(Xa, Xb))

# 3. Adapters: shape, finiteness, near-zero error on clean data (p=20, gamma=0)
X, Ut = generate(20, 0, 1000)
for name, fn in REGISTRY.items():
    try:
        V = fn(X, 2)
        ok = V.shape == (20, 2) and np.isfinite(V).all()
        a = angle(V, Ut)
        check(f"adapter {name}: 20x2, finite, clean-data angle < 10 deg", ok and a < 10, f"{a:.2f} deg")
    except ModuleNotFoundError as e:
        if "robustcov" in str(e):  # expected: robustcov not installable (see VERSIONS.md)
            print(f"EXPECTED-FAIL  adapter {name}: robustcov not installed")
        else:
            check(f"adapter {name}: runs", False, str(e)[:90])
    except Exception as e:
        check(f"adapter {name}: runs", False, f"{type(e).__name__}: {e}"[:90])

# 4. Raw results: recompute a few stored angles from scratch
raw = pd.read_csv(ROOT / "results" / "angles_raw.csv")
raw["gamma"] = raw["gamma"].astype(float)
for m, p, g, s in [("PCA (scikit-learn)", 200, 6.0, 1011), ("PCP (dfm/pcp)", 20, 4.0, 1003),
                   ("ROBPCA (RobPy)", 20, 2.0, 1020)]:
    stored = raw[(raw.method == m) & (raw.p == p) & (raw.gamma == g) & (raw.seed == s)].angle_deg.iloc[0]
    X, Ut = generate(p, g, s)
    now = angle(REGISTRY[m](X, 2), Ut)
    check(f"recompute {m} p={p} g={g:g} seed={s}", abs(now - stored) < 1e-6, f"stored {stored:.4f}, now {now:.4f}")

# 5. Summary table = medians of the raw tables; fallback rows labelled
rr = pd.read_csv(ROOT / "results" / "angles_raw_r.csv")
allraw = pd.concat([raw, rr])
allraw["gamma"] = allraw["gamma"].astype(float)
med = allraw[allraw.status == "ok"].groupby(["method", "p", "gamma"]).angle_deg.median().round(2)
summ = pd.read_csv(ROOT / "results" / "summary.csv")
own = summ[summ.source.str.startswith("this session")].set_index(["method", "p", "gamma"])["median"]
check("summary.csv medians = medians of raw CSVs", np.allclose(own.sort_index(), med.loc[own.index].sort_index()))
check("no failed runs in raw CSVs", (allraw.status == "ok").all(), f"{(allraw.status != 'ok').sum()} failed")
cell = summ[summ.method == "CellPCA (robustcov)"]
check("CellPCA rows are all labelled 'not re-run'", len(cell) == 8 and cell.source.str.contains("not re-run").all())
counts = allraw.groupby(["method", "p", "gamma"]).size()
check("every method/p/gamma has 25 runs", (counts == 25).all(), f"min {counts.min()}, max {counts.max()}")

# 6. R and Python saw the same data (only if the R bridge exchange files are still on this machine)
f = Path(tempfile.gettempdir()) / "hdda_rbridge" / "in" / "X_p20_g4_s1000.csv"
if f.exists():
    X, _ = generate(20, 4, 1000)
    check("R input CSV equals Python data (p=20, g=4, seed 1000)",
          np.allclose(np.loadtxt(f, delimiter=","), X, rtol=0, atol=1e-12))
else:
    print("SKIP  R input CSV check (run r_bridge/run_r.py first)")

print(f"\n{sum(results)}/{len(results)} checks passed")
sys.exit(0 if all(results) else 1)

"""Compare a freshly regenerated results/summary.csv with a saved reference copy.
Run from the project folder (cellpca_validation/):
    python review/compare_summary.py [reference_csv] [max_abs_diff_degrees]
Default reference: results/summary_reference.csv (make it BEFORE re-running, see REVIEW.md, section B).
Only medians and quartiles are compared (run times always differ between machines).
"""
import sys
from pathlib import Path

import pandas as pd

ref = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("results/summary_reference.csv")
tol = float(sys.argv[2]) if len(sys.argv) > 2 else 0.05
if not ref.exists():
    sys.exit(f"reference file {ref} not found: copy results/summary.csv to it before re-running")
old = pd.read_csv(ref)
new = pd.read_csv("results/summary.csv")
key = ["method", "p", "gamma"]
m = old.merge(new, on=key, how="outer", suffixes=("_old", "_new"), indicator=True)
missing = m[m._merge != "both"]
for c in ("median", "q25", "q75"):
    m[f"d_{c}"] = (m[f"{c}_new"] - m[f"{c}_old"]).abs()
m["max_diff"] = m[["d_median", "d_q25", "d_q75"]].max(axis=1)
bad = m[(m._merge == "both") & (m.max_diff > tol)]
print(m[key + ["median_old", "median_new", "max_diff"]].sort_values("max_diff", ascending=False).head(15).to_string(index=False))
print(f"\nrows only in one file: {len(missing)}; rows differing by more than {tol} deg: {len(bad)}")
sys.exit(1 if len(bad) or len(missing) else 0)

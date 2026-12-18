# Independent Verification Run (December 14, 2026)

Environment: Linux, Python 3.12, NumPy 2.5.4, scikit-learn 1.6.1, robustcov 0.2.1, RobPy 0.0.6, pytest 8.4.2, coverage 7.4.4. For `PCP` verification, a local file matching the SHA-256 checksum recorded in `VERSIONS.md` was placed in `vendor/` and is not redistributed. Original archival data remain intact; re-running the commands below updates only derived artifacts and results of the new experiments.

From the repository root, after installing project dependencies and the package with `[all,dev]` extras:

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export PYTHONPATH="$PWD/pkg/src:$PWD"
python3 -m review.conformance
python3 -m review.replay
python3 -m review.reduced_grid
python3 build_applicability_map.py
python3 -m pytest review/test_audit.py
(cd pkg && python3 -m coverage run -m pytest && python3 -m coverage report --precision=2)
python3 slides/check_numbers.py
python3 review/sanity_checks.py
```

- `conformance.csv` evaluates 104 groups across 2,600 rows. The 48 conformance decisions apply solely to the archival synthetic benchmark; `R–R` spread is interpreted as the inter-method discrepancy between the two R references.
- `replay.csv` contains 200 fresh `PCA` and `CellPCA` pairs. Content hashes are computed over C-contiguous array bytes. `control_p20_g6_s1000.npz` stores the frozen input matrix and reference outputs for a control case; the audit test repeats calculations on this fixed `X`. `initialization.csv` records 25 paired seeds at `p = 20, γ = 6`: the `wrap_start` variant passes `DDC(OneStepWrapping)`-imputed data only into the internal initialization routine of `robustcov 0.2.1`, while IRLS iterations run on the original raw matrix `X`.
- `reduced_grid.csv` contains 70 estimates across 30 fresh samples at `n = 100, q = 2, p ∈ {50, 500, 1000}, γ ∈ {0, 6}`. The leading two eigenvalues `0.5p` and `0.35p` are produced by the package generator, with seeds `1000–1004` per regime. `DDC(wrap)` is evaluated at `p = 50` only.
- All 27 package unit tests pass, with **97.31%** statement + branch coverage. All 3 audit tests and the slide-number verification check also pass.
- In `sanity_checks.py`, 22 of 25 checks pass. The R input exchange check is skipped because no temporary R exchange file is present. Under a `0.000001°` tolerance, the following 3 cross-platform differences were observed against archival Windows CSVs:

| Method | p | γ | Seed | Archive (°) | Linux (°) |
|---|---:|---:|---:|---:|---:|
| PCA | 200 | 6 | 1011 | 25.5249 | 25.5904 |
| PCP | 20 | 4 | 1003 | 10.5402 | 13.4083 |
| ROBPCA | 20 | 2 | 1020 | 8.9174 | 8.1108 |

Archival input matrices `X` are not stored on disk, so the exact source of these differences cannot be determined from seed numbers alone, and comparing freshly fitted Python loadings against archival R loadings by seed ID alone is invalid. Cache keys in `compare_py_vs_r.py` now incorporate hashes of `X`, `U`, adapter code, the R script, and Python library versions; switching R or R package versions requires a separate clean cache. On this Linux verification host, CRAN packages `cellWise`, `robustHD`, and the authors' `cellPCA_code.R` were not installed, so R reference comparisons and real-dataset numbers were verified against the persisted project artifacts.

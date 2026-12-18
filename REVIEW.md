# Independent Verification and Review Guide

This guide documents how to independently verify the benchmark scripts, archival results, and methodological choices in `cellpca_validation/`. Automated checks (`review/*.py`, `slides/check_numbers.py`) provide a fast starting point, while Parts B–F cover full reproduction and manual code/methodology auditing.

Commands below are shown for PowerShell from `HDDA_Project\cellpca_validation` (adjust paths for bash/Linux). With the virtual environment in `HDDA_Project\.venv`, set once per session:

```powershell
$py = "..\.venv\Scripts\python.exe"
```

(On a fresh machine, first run `py -3.13 -m venv ..\.venv` and `& $py -m pip install -r requirements.txt`.)

## A. Quick Verification (~10 minutes, no R required)

1. Run the automated sanity checks:
   ```powershell
   & $py review\sanity_checks.py
   ```
   Checks performed:
   - principal-angle metric on analytical test cases (`0°`, `90°`, `17.19°`) and invariance to rotation, sign flip, and scaling;
   - synthetic data generator: covariance eigenvalues, ~20% shifted-cell fraction, and per-seed determinism;
   - each adapter on clean data;
   - recomputation of three archival angles from `results/angles_raw.csv` from scratch;
   - verification that `summary.csv` matches the medians of raw runs;
   - verification that archival fallback `CellPCA` rows are explicitly labeled;
   - 25 runs per synthetic grid point.
2. Verify that reported numbers match persisted result tables (repository only):
   ```powershell
   & $py slides\check_numbers.py
   ```
3. Visually cross-check 3–4 headline numbers in the presentation against `results/summary.csv`.

## B. Full Reproduction (~30 minutes; requires R for the R reference part)

Back up existing results first before overwriting any CSVs:

0. Create a backup once before re-running:
   ```powershell
   Copy-Item results results_backup -Recurse
   Copy-Item results\summary.csv results\summary_reference.csv
   ```
1. Python benchmarks (`DDC` at `p = 200` is the slowest step, ~10 minutes):
   ```powershell
   Remove-Item results\angles_raw.csv
   & $py run_experiment.py --methods pca pcp robpca spca ddc --seeds 25
   ```
2. R reference benchmarks:
   - Install R 4.6.x and CRAN packages: `install.packages(c("cellWise","RobStatTM","rrcov","robustHD"))`.
   - Download the authors' `cellPCA` zip archive (link and SHA-256 in `VERSIONS.md`) and unpack `cellPCA_code.R` to:
     `vendor\r_cellpca_download\extracted\cellPCA_R_code_and_example_script\cellPCA_code.R`.
   - If R is installed in a non-default location, set `$env:RSCRIPT = "...\Rscript.exe"` and `$env:RLIB = "..."`.
   ```powershell
   Remove-Item results\angles_raw_r.csv
   & $py r_bridge\run_r.py --method macropca --seeds 25
   & $py r_bridge\run_r.py --method cellpca --seeds 25
   ```
3. Rebuild summaries and compare against the backup:
   ```powershell
   & $py summarize.py
   & $py review\compare_summary.py
   ```
   - **On the same machine:** expected difference is `< 0.05°`.
   - **On a different OS/LAPACK build:** small sample differences are expected because `multivariate_normal` factorizes a covariance matrix with repeated `0.10` eigenvalues (see `VERSIONS.md` and `review/RECHECK.md`). Run with a wider tolerance, e.g., `& $py review\compare_summary.py results\summary_reference.csv 3`, and verify that new medians stay within archival IQRs and all qualitative conclusions hold.
4. Restore the original results if needed:
   ```powershell
   Remove-Item results -Recurse
   Rename-Item results_backup results
   ```

## C. Code Review Checklist

| File | Reviewer Questions |
|---|---|
| `metrics.py` | Is taking the **smallest** singular value correct for the **largest** principal angle? What if `V` is not orthonormal? |
| `scenarios/paper_setting.py` | Does RNG call order match the baseline script? Are all cellwise shifts positive (`+γσ_j`)? |
| `adapters/*.py` | Loading orientation: `scikit-learn` stores `k × p`, `RobPy` stores `p × k`; does every adapter return `p × q`? |
| `adapters/pcp_dfm.py` | Median centering and `maxiter=300` — does `PCP` converge across all settings (see D7)? |
| `adapters/ddc_robpca.py` | Default `DDC` followed by `ROBPCA` on imputed data — is this the intended two-step pipeline? |
| `run_experiment.py` | Are errors recorded cleanly (`status`) rather than dropped silently? Can resumable runs mix code versions? |
| `r_bridge/fit_r.R`, `run_r.py` | Does R receive bit-identical `X`? Are `MacroPCA` / `cellPCA` parameters justified (see D1, D3)? |
| `summarize.py` | Medians and quartiles computed only over `status == ok`; fallback rows clearly isolated. |

## D. Methodological Decisions Audit

| # | Decision | Potential Concern | How to Check |
|---|---|---|---|
| D1 | `MacroPCA` with `scale = FALSE` (`cellWise` default is `TRUE`) | Changes target subspace (covariance vs. correlation) | Run `r_bridge/check_macropca_scale.py` (`scale=TRUE` vs `scale=FALSE`, recorded in `results/macropca_scale_check.csv`) |
| D2 | `DDC -> ROBPCA` with `RobPy` defaults | Underperforms expectations at `p = 20, γ = 4..6` | Run `r_bridge/diagnose_ddc.py` comparing `OneStepWrapping` and `min_correlation=0.3` against R `cellWise::DDC` |
| D3 | Authors' `cellPCA` with default settings | Paper simulations might use non-default tuning | Verify against the simulation section of arXiv:2408.13596 |
| D4 | Synthetic generator approximates the paper | 3rd eigenvalue `0.11`, one-sided positive shifts, uniform 20% cellwise mask | Cross-check against the paper's simulation specification |
| D5 | Refactor equivalence checked via bootstrap CI rather than bit-identical values | Different LAPACK builds produce different factorizations | Verified via frozen control matrix `results/control_p20_g6_s1000.npz` and SHA-256 caches |
| D6 | Early timing numbers measured under parallel runs | Wall clock may be noisy | Pure single-process `fit()` timings recorded in `results/real_datasets_summary.csv` |
| D7 | Warnings suppressed during batch runs | `PCP` non-convergence within `maxiter=300` could go unnoticed | Checked across all 200 synthetic runs (converged); non-convergence on `Glass` explicitly flagged in `failure_catalog.csv` |
| D8 | Initial R validation gate used `γ = 6` medians only | High variance at `p = 20, γ = 4` (IQR `6.7°–30.0°`) | Full quantiles reported in `results/summary.csv` and `results/py_vs_r_summary.csv` |

## E. Claim-to-Evidence Verification

| Claim | Source of Evidence |
|---|---|
| R `cellPCA` is `10.8×` / `6.7×` better than `PCA` at `γ = 6` | `results/summary.csv`, `γ = 6` rows |
| `TopGear` vignette reproduced (`296×11`, `cutoffOD = 1.737869`, 126 flagged cells) | `results/topgear_check_output.txt` vs. `cellWise` `MacroPCA_examples` vignette |
| `robustcov` `CellPCA` initialization sensitivity at `p = 20, γ = 6` | `results/py_vs_r_summary.csv` and `results/initialization.csv` |
| `DDC -> ROBPCA` default scale inflation (`1.91×`) fixed by `OneStepWrapping` | `results/ddc_diagnostic.csv` |
| `1.15%` clean rows at `p = 20` under 20% cellwise contamination | `(1 - 0.20)^20 = 0.01153` |

## F. Manual External Checks

- [x] Verified OpenML dataset `45090` (https://www.openml.org/d/45090): Golub Leukemia (`72 × 7129`, 47 ALL / 25 AML).
- [x] Verified KU Leuven Robust Statistics Software link (https://wis.kuleuven.be/statdatascience/robust/software) and SHA-256 of `cellPCA_code.R`.
- [x] Verified `robustcov 0.2.1` PyPI installation and full 200-dataset + real-dataset benchmarks.
- [x] Verified simulation protocol against arXiv:2408.13596 (D3, D4).
- [ ] Rehearse the final defense talk aloud with a timer (`8–10 min` including `2-min` live demo).

## G. GitHub Pull-Request Review Workflow

1. Create a feature branch (e.g., `fix-ddc-adapter`), commit changes, and push.
2. Open a Pull Request describing the motivation and test evidence.
3. Have a teammate review **Files changed**, approve, and merge into `main`.

## Team Review Ownership

| Member | Focus Areas |
|---|---|
| Lev Lesnoi | Parts A, B (full pipeline reproduction, R bridge, packaging, worked example) |
| Dinara Bairamgazieva | Parts D, E, F (methodology alignment, claim verification, external dataset specs) |
| Semen Vashurin | Parts C, G (code review, Linux recheck, conformance/replay/initialization audits) |

# Final Applicability and Failure Map (HDDA, Team 4)

Colors represent practical 10°/20° tolerance bands against R cellPCA (or against R MacroPCA on TopGear NA and Glass raw). N/A indicates no comparable angle. The separate Slide 9 conformance criterion is computed in `conformance.csv`.

![Applicability and Failure Map](fig_applicability_map.png)

## 1. Practical Tool Selection Matrix (Decision Guide)

| Scenario / Data Characteristics | Recommended Tool | What to Avoid and Why |
|---|---|---|
| Glass clean and Golub | `CellPCA (robustcov 0.2.1)` as primary candidate | On both Golub variants, the angle exceeds 10° (`WARN`) and warrants domain inspection |
| Low-dimensional heavy shifts (`p = 20, γ = 6`) | Evaluate `DDC(wrap)` (`get_adapter('ddc_wrap')`) | Comparison against truth `U` in `ddc_diagnostic.csv` does not directly provide an angle to R `cellPCA` |
| **Real missing values (`NaN`, e.g., `TopGear`)** | **`CellPCA (robustcov 0.2.1)`** (`0.05 s`, `7.35°` vs. R `MacroPCA`) or **`DDC(wrap) -> ROBPCA`** (`6.85°`) | `Spherical PCA (RobPy)` **times out >60 s**; `PCP (dfm/pcp)` produces a **silent failure (`80.07°`)**; `PCA` and `ROBPCA` require prior imputation |
| **Raw spectral data with zero-variance channels (`Glass` raw)** | **`R MacroPCA`** (automatic `checkDataSet`) or **`CellPCA (robustcov 0.2.1)`** after scale checks | `RobPy DDC` crashes with `ValueError (<=3 unique values)`; authors' `R cellPCA` requires prior `checkDataSet()` filtering |
| **Unscaled covariance subspace $\Sigma$ required** | Explicitly pass `scale = FALSE` to `R MacroPCA` | By default, `MacroPCA(scale = TRUE)` targets the correlation subspace: even on clean data ($p=20, \gamma=0$), error is 23.85° vs. 3.96° with `scale = FALSE` |

## 2. Catalog of Verified Failure Modes (Failure Catalog)

| ID | Tool | Regime | Failure Type | Measured Evidence | Mitigation / Workaround |
|---|---|---|---|---|---|
| **F1** | CellPCA (robustcov 0.2.1) | Low-p heavy cellwise contamination (p=20, gamma=4..6, 20% cells) | Large errors and initialization sensitivity | p=20, gamma=6: median angle vs R cellPCA = 45.01 deg (IQR 5.56-52.70 deg, pass<=5deg=20%); vs p=200: 3.45 deg (pass<=10deg=100%) | Test alternative initialization at p=20, gamma=6. Check Golub separately (WARN). |
| **F2** | DDC->ROBPCA (RobPy 0.0.6 default) | Cellwise contamination (p=20, gamma=4..6; p=200, gamma=4..6) | Scale inflation in default CellwiseOneStepM | p=20, gamma=6 (10 seeds): scale_ratio=1.91x, recall=0.881, angle=25.16 deg; with OneStepWrapping: scale_ratio=1.44x, recall=0.993, angle=4.51 deg | Pass scale_estimator=OneStepWrapping() (exposed as get_adapter('ddc_wrap') in cellpca-adapters). |
| **F3** | RobPy DDC (robpy 0.0.6) | Any call with min_correlation < 0.5 | Implementation bug (hardcoded constant) | p=20, gamma=4: unpatched min_correlation=0.3 gives 31.35 deg (bit-identical to default 0.5); patched + OneStepWrapping drops error to 18.42 deg | Use DDCRobPCAAdapter(patch_min_correlation=True) in cellpca-adapters; report upstream to RobPy. |
| **F4** | RobPy DDC (default & wrapping) | High-dimensional data (p >= 500: Golub-500, Glass p=737, Golub p=7129) | O(p^2) scalability timeout | Timeout (>60s) on golub_top500 (timeout (>60s)), glass_clean (p=737), and golub_full (p=7129); p=200 already ~40s/run | Restrict RobPy DDC to p <= 200; for p >= 500 use CellPCA (robustcov) or R MacroPCA(fastDDC=TRUE). |
| **F5** | RobPy DDC (default & wrapping) | Raw spectral data with zero-variance channels (Glass raw, 180x750) | Explicit crash on low-cardinality columns | glass_raw: error: ValueError: Columns with less than 3 unique values are not supported. | Pre-filter zero-scale / near-constant columns (equivalent to cellWise::checkDataSet) before DDC. |
| **F6** | Spherical PCA (RobPy PCALocantore) | Data with missing values (TopGear, 296x11, 95 NAs) | Timeout on missing data | topgear_scaled_na: timeout (>60s) (60.0s vs 0.00s on complete TopGear) | Guarded upfront in cellpca_adapters.SphericalPCAAdapter (supports_nan=False -> immediate ValueError). |
| **F7** | PCP (dfm/pcp) | Missing values (TopGear NA) & spectral data (Glass) & covariance subspace | Silent NaN corruption + estimand mismatch + slow convergence | topgear_scaled_na: silent non-convergence -> 80.07 deg vs R MacroPCA; synthetic p=200 gamma=6 plateaus at 6.89 deg vs U (different estimand); Glass non-convergent at maxiter=300 | Guarded against NaN in cellpca_adapters.PCPAdapter; treat PCP as a bounded-error baseline, not a covariance PCA replacement. |
| **F8** | ROBPCA / Spherical PCA / PCA | Dense cellwise contamination (synthetic gamma=6) & Golub microarray | Breakdown under cellwise outliers (expected by theory) | ROBPCA at p=200 gamma=6: 25.28 deg vs R cellPCA; Golub-Full: 80.47 deg vs R cellPCA | Use cellwise-robust methods (CellPCA, MacroPCA, or DDC(OneStepWrapping)->ROBPCA for p<=200). |
| **F9** | R cellPCA (authors' code) | Unfiltered datasets with >50% NA row (TopGear 296x11) or zero-var cols (Glass raw) | Strict input refusal (by design) | Refuses topgear_scaled_na (Ford Mondeo has 6/11 NAs) and glass_raw (13 zero-var cols) with explicit checkDataSet() error; runs cleanly once filtered. | Run cellWise::checkDataSet(X)$remX first; note runtime reaches 157.9s on Golub (72x7129). |

## 3. Reproducible Bug Notes for Upstream Maintainers

1. **`RobPy` (`robpy 0.0.6`, 3 findings):**
   - *Hardcoded correlation cutoff:* `robpy/outliers/ddc.py:_get_predicted_values()` hardcodes `np.abs(r) >= 0.5` instead of `self.min_correlation` (so setting `min_correlation < 0.5` has no effect).
   - *Default scale inflation:* `CellwiseOneStepM` pairs `Huber(b=2.5)` with `delta=0.845` (inconsistent with $\mathbb{E}[\min(Z^2, 2.5^2)] = 0.9675$), inflating scale estimates by 1.83×–1.91× under 20% cellwise shifts. Switching to `OneStepWrapping()` restores agreement with R `cellWise::DDC` (flag Jaccard `0.972`, angle `2.41°`).
   - *Missing-value timeout:* `PCALocantore` (`Spherical PCA`) exceeded 60 s on `TopGear` with missing values. Our package adapter (`SphericalPCAAdapter`) rejects `NaN`s upfront.
2. **`robustcov` (`robustcov 0.2.1`, 1 finding):**
   - At `p = 20, γ = 6`, results are sensitive to initialization. The paired initialization experiment is recorded in `results/initialization.csv`.

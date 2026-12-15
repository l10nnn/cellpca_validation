# Final Report: Independent Validation of Cellwise-Robust PCA Tools in Python Against R References

**Course:** High-Dimensional Data Analysis (HDDA), Industrial Track  
**Team:** Team 4  
**Date:** November 26, 2026  
**Code & Artifacts:** `cellpca_validation/`, installable pip package `cellpca-adapters` (`0.1.0`)

---

## 1. Executive Summary

Classical PCA and rowwise-robust methods (`ROBPCA`, `Spherical PCA`) break down under cellwise contamination, where outlying values are scattered across individual entries of a data matrix $X \in \mathbb{R}^{n \times p}$: at 20% cellwise contamination, the probability of a completely clean row is $0.8^{20} \approx 1.15\%$ at $p=20$ and practically zero at $p=200$. In R, the established references are `cellWise::MacroPCA` (Hubert, Rousseeuw, & Van den Bossche, 2019) and `cellPCA` (Centofanti, Hubert, & Rousseeuw, 2024, arXiv:2408.13596). Several Python implementations exist (`robustcov.CellPCA`, `RobPy` with `DDC` and `ROBPCA`, `dfm/pcp`), but no systematic independent validation against the R references had been published.

The validation covers the following areas.
1. **Direct pairwise Python vs. R comparison** across 200 synthetic datasets ($n=100$, $p \in \{20, 200\}$, 20% shifted cells, $\gamma \in \{0, 2, 4, 6\}$, 25 seeds), running R strictly as a black box via `Rscript` + CSV (no `rpy2`).
2. **Diagnostics for `robustcov 0.2.1` and `RobPy 0.0.6`** isolating initialization sensitivity and scale/threshold defects.
3. **Real-dataset validation** on `TopGear`, `Glass`, and `Golub` (up to $72 \times 7129$), explicitly testing real missing values (`NaN`) and zero-variance spectral channels.
4. **Packaging our 6 unified adapters, metrics, synthetic scenarios, runner, and optional black-box R bridge** into a standalone pip package `cellpca-adapters` (`0.1.0`) with **97.31%** test coverage (27/27 passed, zero vendored third-party code).
5. **A data-driven Applicability & Failure Map** cataloging 9 verified failure modes (`F1`–`F9`), a practical decision guide, and reproducible maintainer bug reports.

### Headline Findings
- At γ=6 the median CellPCA angle to R cellPCA was 3.45° at p=200 and 45.01° at p=20. Full Golub yielded 10.75° (WARN), with a single timing of 3.02 s versus 157.89 s for R cellPCA.
- **`RobPy 0.0.6` (`DDC -> ROBPCA`) has two concrete defects:** its default `CellwiseOneStepM` scale estimator inflates scale by **1.83×–1.91×**, driving error to **25.16°–41.17°** at $p=20, \gamma=6$, and `_get_predicted_values()` hardcodes `>= 0.5` instead of `self.min_correlation`. Switching to `OneStepWrapping()` cuts error to **4.51°** (**2.41°** vs. R `cellWise::DDC -> ROBPCA`, Jaccard flag overlap **0.972**). Due to its pure-Python $O(p^2)$ loop without `fastDDC`, RobPy `DDC` times out (`>60 s`) for all $p \ge 500$.
- On incomplete TopGear, Spherical PCA exceeded 60 s and PCP returned a subspace 80.07° from MacroPCA.

---

## 2. Methodology, Protocol, and Environment

### 2.1. Systems Under Test and R References
- **R References (black-box `Rscript` 4.6.2 + CSV, no `rpy2`):**
  - `cellWise::MacroPCA` (`cellWise 2.5.7`), verified beforehand by reproducing the `MacroPCA_examples` vignette on `TopGear` exactly (`296×11`, `cutoffOD = 1.737869`, `cutoffSD = 3.034854`, `126` flagged cells).
  - Authors' `cellPCA` R code (`cellPCA_code.R`, KU Leuven software page, run locally as a black box and never redistributed).
- **Python Systems Under Test (Python 3.13.5):**
  - `CellPCA` (`robustcov 0.2.1` — unavailable on PyPI during the Nov 4 progress report, subsequently restored as `0.2.1` and fully benchmarked here).
  - `DDC -> ROBPCA` (`robpy 0.0.6`, default and diagnostic configurations with `OneStepWrapping` / `HuberOneStepM`).
  - `PCP` (`dfm/pcp`, loaded via SHA-256 verification and not bundled in our package).
- **Baselines:** classical `PCA` (`scikit-learn 1.6.1`), casewise-robust `ROBPCA` and `Spherical PCA` (`robpy 0.0.6`).

### 2.2. Evaluation Metrics
1. **Largest principal angle** between $\operatorname{span}(V)$ and $\operatorname{span}(U)$:
   $$\theta_{\max}(V, U) = \arccos\!\bigl(\sigma_{\min}(Q_V^\top Q_U)\bigr) \in [0^\circ, 90^\circ],$$
   where $Q_V, Q_U$ are orthonormal bases. The metric is invariant to column ordering, sign flips, loading scale, and in-subspace rotations. We report both error against ground truth $\theta_{\max}(\hat{V}, U)$ (synthetic) and **direct pairwise disagreement** $\theta_{\max}(\hat{V}_{\text{Py}}, \hat{V}_{\text{R}})$ on identical matrices $X$ (synthetic and real).
2. **Cellwise outlier flagging agreement:** Precision, Recall, F1, and Jaccard overlap against ground-truth contamination masks (synthetic) and against R `MacroPCA` / `cellPCA` flags (real datasets).

### 2.3. Synthetic Setting and Methodological Check D1 (`MacroPCA` Scaling)
Our generator (`scenarios/paper_setting.py`) approximates Centofanti et al. (2024): $n = 100$, $p \in \{20, 200\}$, random orthonormal $O$, eigenvalues $(9.57, 6.70, 0.11, 0.10, \dots)$ for $p=20$ and $(104.88, 73.42, 0.11, 0.10, \dots)$ for $p=200$, true subspace $U = O_{:,1:2}$. Independently with probability 20%, each cell receives a shift $+\gamma \sigma_j$ for $\gamma \in \{0, 2, 4, 6\}$ across 25 seeds (`1000..1024`).

**Sensitivity check (`MacroPCA` `scale = FALSE` vs. `TRUE`, `results/macropca_scale_check.csv`, 25 seeds):** Because the true subspace $U$ belongs to the unscaled covariance $\Sigma$, enabling `MacroPCA`'s default `scale = TRUE` estimates the correlation subspace instead. Even on clean data ($\gamma = 0$), `scale = TRUE` yields median error **23.85°** ($p=20$) and **22.72°** ($p=200$), compared to **3.96°** and **3.62°** with `scale = FALSE` (pairwise angle **23.07° / 22.52°**). Using `scale = FALSE` for synthetic comparisons is therefore empirically validated.

---

## 3. Synthetic Benchmark: Direct Pairwise Python vs. R Validation

**Recheck, 14 December 2026.** All 400 archived R angles to U agree across files. No fresh R fits were made here. All [104 summary groups](results/py_vs_r_summary.csv) were checked against 2,600 records.

**Slide 9 tolerance.** We interpret R–R as the angle between MacroPCA and cellPCA on each shared input. Compare median Python to R cellPCA angle with max(1°, 95th percentile of 25 R–R angles) per setting. [All 48 decisions](results/conformance.csv) yield 7 of 8 settings for CellPCA, 6 for PCP, 5 for DDC, 4 each for PCA and ROBPCA, 2 for Spherical PCA. At p=20, γ=4 even 29.70° passes a 40.24° limit. Between-method spread cannot measure within-method repeatability. The map uses separate practical cutoffs of 10° and 20°. The table is selective. Full results include γ=2.

![Direct pairwise subspace angles: Python vs R cellPCA](results/fig_py_vs_r.png)

### Table 1. Direct Subspace Comparison vs. R `cellPCA` Reference (Median over 25 Seeds)

| $p$ | $\gamma$ | Method | Angle vs. $U$ (°) | Angle vs. R `cellPCA` (°) | IQR vs. R (°) | Pass $\le 5^\circ$ | Pass $\le 10^\circ$ | Time (s) |
|---:|---:|---|---:|---:|---|---:|---:|---:|
| 20 | 0 | R `cellPCA` (ref.) | 3.57 | — | — | — | — | 0.95 |
| 20 | 0 | R `MacroPCA` (inter-ref.) | 3.96 | 1.80 | 1.58–2.17 | 100% | 100% | 0.04 |
| 20 | 0 | `CellPCA (robustcov 0.2.1)` | 3.69 | 0.68 | 0.55–0.93 | 100% | 100% | 0.07 |
| 20 | 0 | `DDC->ROBPCA (RobPy def.)` | 3.87 | 1.29 | 1.22–1.73 | 100% | 100% | 0.76 |
| 20 | 0 | `PCP (dfm/pcp)` | 4.85 | 3.14 | 2.70–3.90 | 92% | 100% | 0.03 |
| 20 | 4 | R `cellPCA` (ref.) | 16.54 | — | — | — | — | 1.63 |
| 20 | 4 | R `MacroPCA` (inter-ref.) | 21.44 | 16.34 | 12.28–21.58 | 0% | 8% | 0.12 |
| 20 | 4 | `CellPCA (robustcov 0.2.1)` | 31.37 | 29.70 | 24.86–35.30 | 0% | 8% | 0.07 |
| 20 | 4 | `DDC->ROBPCA (RobPy def.)` | 34.12 | 31.82 | 25.68–38.23 | 0% | 0% | 0.57 |
| 20 | 4 | `PCP (dfm/pcp)` | 10.09 | 17.90 | 9.89–31.15 | 0% | 28% | 0.03 |
| 20 | 6 | R `cellPCA` (ref.) | **4.05** | — | — | — | — | 0.97 |
| 20 | 6 | R `MacroPCA` (inter-ref.) | 5.67 | **3.77** | 3.38–4.51 | 80% | 96% | 0.05 |
| 20 | 6 | `CellPCA (robustcov 0.2.1)` | **45.92** | **45.01** | 5.56–52.70 | 20% | 28% | 0.05 |
| 20 | 6 | `DDC->ROBPCA (RobPy def.)` | 41.17 | 41.91 | 15.16–57.09 | 8% | 16% | 0.73 |
| 20 | 6 | `PCP (dfm/pcp)` | 10.09 | 9.85 | 8.87–12.09 | 0% | 56% | 0.05 |
| 20 | 6 | `PCA` / `ROBPCA` / `Spherical` | 42.8–47.8 | 43.0–47.9 | — | 0% | 0% | 0.00–0.13 |
| 200 | 0 | R `cellPCA` (ref.) | 3.30 | — | — | — | — | 4.87 |
| 200 | 0 | `CellPCA (robustcov 0.2.1)` | 3.30 | **0.13** | 0.12–0.15 | 100% | 100% | 0.04 |
| 200 | 4 | R `cellPCA` (ref.) | 7.02 | — | — | — | — | 5.50 |
| 200 | 4 | `CellPCA (robustcov 0.2.1)` | **4.80** | 5.27 | 3.97–6.54 | 44% | 100% | 0.08 |
| 200 | 4 | `DDC->ROBPCA (RobPy def.)` | 17.20 | 15.93 | 14.28–17.24 | 0% | 0% | 37.42 |
| 200 | 4 | `PCP (dfm/pcp)` | 6.90 | 6.56 | 5.74–7.07 | 4% | 100% | 0.30 |
| 200 | 6 | R `cellPCA` (ref.) | **3.79** | — | — | — | — | 5.23 |
| 200 | 6 | R `MacroPCA` (inter-ref.) | 5.50 | 3.97 | 3.86–4.44 | 88% | 96% | 0.42 |
| 200 | 6 | `CellPCA (robustcov 0.2.1)` | **5.04** | **3.45** | 2.11–4.32 | **88%** | **100%** | **0.08** |
| 200 | 6 | `DDC->ROBPCA (RobPy def.)` | 14.16 | 13.55 | 10.68–15.85 | 0% | 12% | 40.55 |
| 200 | 6 | `PCP (dfm/pcp)` | 6.90 | 6.00 | 5.48–6.38 | 0% | 100% | 0.37 |
| 200 | 6 | `PCA` / `ROBPCA` / `Spherical` | 24.9–25.3 | 25.0–25.3 | — | 0% | 0% | 0.00–0.14 |

---

## 4. Root-Cause Investigations

### 4.1. Why `CellPCA (robustcov 0.2.1)` Collapses at $p = 20, \gamma = 6$ but Succeeds at $p = 200$
Archived runs with `robustcov 0.2.1` confirmed the earlier `0.2.0` lead (`results/robustcov_021_diagnostic.csv`): at $p=20, \gamma=6$, the median error is **45.92°**, with stark bimodality (IQR **7.34°–52.52°**).
- Changing case_b to 100 and case_c to 200 altered angles to U by up to 0.00293° here and 0.01197° across the grid.
- [Paired Linux experiment](results/initialization.csv), p=20, γ=6. DDC with OneStepWrapping imputation was applied only to the initialization input. Iterations used original X. Median initial error fell from 44.90° to 5.16° and final error to U from 42.02° to 3.97°. Error improved in 24 of 25 pairs. Convergence counts were 20 and 25. Initialization also changes fixed residual scales, so objective values cannot be directly compared. Local optimality remains unproven.

### 4.2. Why Default `DDC -> ROBPCA` (`RobPy 0.0.6`) Failed — Two Verified Defects
Head-to-head comparison of `robpy.outliers.DDC` against R `cellWise::DDC` on identical datasets ($p=20$, 10 seeds, `results/ddc_diagnostic.csv`) isolated two independent bugs:

| DDC Variant ($p = 20$, 10 seeds) | $\gamma = 4$: Angle vs. $U$ (°) | $\gamma = 4$: Recall | $\gamma = 6$: Angle vs. $U$ (°) | $\gamma = 6$: vs. R DDC (°) | $\gamma = 6$: $\hat{\sigma}/\sigma$ | $\gamma = 6$: Recall | $\gamma = 6$: Jaccard vs. R |
|---|---:|---:|---:|---:|---:|---:|---:|
| **R `cellWise::DDC -> ROBPCA`** | 22.43 | 0.709 | **4.74** | 0.00 | 1.415 | 0.997 | 1.000 |
| `RobPy DDC` (default: `CellwiseOneStepM`) | 31.35 | 0.270 | 25.16 | 24.55 | **1.914** | 0.881 | 0.861 |
| `RobPy DDC` (`min_corr=0.3`, unpatched) | 31.35 | 0.270 | 25.16 | 24.55 | 1.914 | 0.881 | 0.861 |
| **`RobPy DDC` (`OneStepWrapping`)** | 22.43 | 0.539 | **4.51** | **2.41** | **1.444** | **0.993** | **0.972** |
| **`RobPy DDC` (`OneStepWrapping` + patch `min_corr=0.3`)** | **18.42** | 0.589 | **4.57** | 2.57 | 1.444 | 0.993 | **0.973** |

1. **Scale inflation:** `CellwiseOneStepM` pairs `Huber(b=2.5)` with `delta=0.845` (inconsistent with $\mathbb{E}[\min(Z^2, 2.5^2)] = 0.9675$), inflating estimated scales to **1.91×** and masking cellwise outliers. Passing `OneStepWrapping()` (analogous to `cellWise::estLocScale(type="wrap")`) restores near-exact parity with R `cellWise::DDC`.
2. **Hardcoded threshold bug:** `robpy/outliers/ddc.py:_get_predicted_values()` hardcodes `np.abs(r) >= 0.5` instead of `self.min_correlation`, silently ignoring any `min_correlation < 0.5`.

---

## 5. Real-Dataset Validation (`TopGear`, `Glass`, `Golub`)

All three datasets were exported to bit-identical matrices shared by Python and R (`r_bridge/export_real_data.py`):
- **`TopGear`** (`robustHD::TopGear`, exact `cellWise` vignette preprocessing + `estLocScale` robust scaling): `296 × 11` with 95 real `NaN`s (`topgear_scaled_na`) and complete-case subset `245 × 11` (`topgear_cc_scaled`), $q = 2$.
- **`Glass`** (`cellWise::data_glass`, EPXMA spectra): raw `180 × 750` (13 zero-scale edge channels) and `checkDataSet`-filtered `180 × 737`, $q = 4$.
- **`Golub`** (OpenML `45090`, verified: `Leukemia`, 47 ALL / 25 AML, 0 `NaN`s, 0 zero-MAD columns): full `72 × 7129` and top-500 highest-MAD genes (`72 × 500`), $q = 2$.

![Real-dataset validation: subspace disagreement and scalability](results/fig_real_datasets.png)

### Table 2. Real-Dataset Benchmark (`results/real_datasets_summary.csv`, Pure `fit()` Time, 60 s Python Timeout)

| Method | TopGear (`245×11`) vs. R `cellPCA` | TopGear NA (`296×11`) vs. R `MacroPCA` | Glass raw (`180×750`) | Glass clean (`180×737`) vs. R `cellPCA` | Golub-500 (`72×500`) vs. R `cellPCA` | Golub-Full (`72×7129`) vs. R `cellPCA` |
|---|---:|---:|---|---:|---:|---:|
| **R `cellPCA` (ref.)** | 0.00° (`1.14 s`) | `REFUSED` (`checkDataSet`) | `REFUSED` (`checkDataSet`) | 0.00° (`18.40 s`) | 0.00° (`9.98 s`) | 0.00° (`157.89 s`) |
| **R `MacroPCA` (inter-ref.)** | 4.67° (`0.15 s`) | 0.00° (`0.13 s`) | OK (`0.98 s`, −13 cols) | 14.28° (`0.95 s`) | 27.37° (`0.29 s`) | 25.93° (`9.18 s`) |
| **`CellPCA (robustcov 0.2.1)`** | **3.05°** (`0.08 s`, F1=0.822) | **7.35°** (`0.05 s`, F1=0.656) | OK (`15.57°` vs MP, `0.55 s`) | **5.24°** (`0.54 s`, F1=0.675) | **10.99°** (`0.12 s`, F1=0.904) | **10.75°** (`3.02 s`, F1=0.899) |
| **`DDC(wrap)->ROBPCA`** | 4.64° (`0.25 s`, F1=0.557) | **6.85°** (`0.24 s`, F1=0.609) | `ValueError` (≤3 uniq.) | `timeout (>60s)` | `timeout (>60s)` | `timeout (>60s)` |
| **`DDC(def)->ROBPCA`** | 4.16° (`0.23 s`, F1=0.560) | 6.87° (`0.25 s`, F1=0.580) | `ValueError` (≤3 uniq.) | `timeout (>60s)` | `timeout (>60s)` | `timeout (>60s)` |
| **`PCP (dfm/pcp)`** | 18.95° (`0.03 s`) | **80.07°** *(silent fail)* | 22.07°* (`7.65 s`) | 15.84°* (`7.63 s`) | 72.74° (`1.05 s`) | 79.24° (`13.27 s`) |
| **`ROBPCA (RobPy)`** | 4.10° (`0.09 s`) | `ValueError` (`NaN`) | 16.85° vs MP (`0.11 s`) | 5.60° (`0.10 s`) | 27.01° (`0.07 s`) | 80.47° (`0.10 s`) |
| **`Spherical PCA (RobPy)`** | 9.65° (`0.00 s`) | **`timeout >60s` (`NaN`)** | 12.12° vs MP (`0.12 s`) | 11.50° (`0.11 s`) | 81.00° (`0.04 s`) | 88.51° (`22.20 s`) |
| **`PCA (scikit-learn)`** | 81.02° (`0.00 s`) | `ValueError` (`NaN`) | 17.66° vs MP (`0.00 s`) | 6.78° (`0.00 s`) | 77.89° (`0.01 s`) | 76.45° (`0.01 s`) |

*\*`PCP` did not converge within 300 iterations on `Glass` (`WARNING: convergence not reached`).*

**`TopGear` Cellwise Flag Audit (`results/topgear_flagged_comparison.csv`):** All 4 cellwise-robust methods unanimously flagged the canonical outliers from the `cellWise` vignette: `BMW i3` (`MPG = +24.88σ`), `Chevrolet Volt` / `Vauxhall Ampera` (`MPG = +11.12σ`), `Bugatti Veyron` (`Price = +6.24σ`, `Length`), `Pagani Huayra` (`Price = +6.00σ`), `Renault Twizy` (5 features), `Aston Martin Cygnet` (`Length`, `Price`), and `Ssangyong Rodius` (`Acceleration`, known `0.0` data-entry error).

---

## 6. Applicability & Failure Map and Decision Guide

![Applicability and Failure Map across synthetic and real regimes](results/fig_applicability_map.png)

### Practical Tool-Selection Guide
- CellPCA reached 5.24° on clean Glass. Both Golub results merit scrutiny (10.99°, 10.75°). F1 measures agreement with R flags.
- DDC(wrap) was useful at p=20, γ=6. At γ=4 its error to U remained 22.43°. N/A indicates missing direct R cellPCA comparison.
- **Data with real missing values (`NaN`):** Use `CellPCA (robustcov 0.2.1)` or `DDC(wrap) -> ROBPCA`; never pass raw `NaN`s into `Spherical PCA (RobPy)` (timeout) or `PCP (dfm/pcp)` (silent 80° failure).
- **Raw spectral/sparse matrices with zero-variance columns:** Pre-filter constant columns (equivalent to `cellWise::checkDataSet`) before running `RobPy DDC` or R `cellPCA`.

The full 9-entry failure catalog (`F1`–`F9`) and maintainer bug reports for `RobPy` (3 issues) and `robustcov` (1 issue) are recorded in `results/failure_catalog.csv` and `results/APPLICABILITY_REPORT.md`.

---

## 7. Deliverable Package (`cellpca-adapters 0.1.0`) & Reproducibility

`cellpca_validation/pkg/` provides a standalone PEP 621 pip package (`setuptools`, `src`-layout) containing **exclusively our own code** (third-party packages are external/optional dependencies; unlicensed code — `dfm/pcp` and authors' `cellPCA_code.R` — is never bundled; R is invoked strictly as a black box via `Rscript` + CSV):

- **Unified contract:** `BasePCAAdapter` / `FitResult(method, loadings, seconds, cell_flags, metadata)` plus callable `adapter(X, q) -> (p, q)`.
- **6 unified adapters:** `PCAAdapter`, `ROBPCAAdapter`, `SphericalPCAAdapter` *(upfront `NaN` guard)*, `DDCRobPCAAdapter` *(exposing `scale_estimator="wrapping"` and `patch_min_correlation=True`)*, `CellPCARobustcovAdapter`, and `PCPAdapter` *(upfront `NaN` guard + SHA-256 verification)*.
- **Validation toolkit:** `metrics.py`, `scenarios.py`, `r_bridge.py` (`RReferenceAdapter`), and `runner.py`.
- **Verification:**
  - Original team record (26 Nov). Clean wheel & sdist build with zero warnings (`cellpca_adapters-0.1.0-py3-none-any.whl`, `.tar.gz`).
  - 14 Dec 2026: 27/27 package tests passed, statement and branch coverage 97.31% (target 80%).
  - Original team record (26 Nov). Verified live from an external directory across all 8 Python adapter configurations and live against `Rscript.exe` (`MacroPCA`: 5.67°, F1=0.954; `cellPCA`: 4.62°, F1=0.994).
  - Three audit tests and the slide check passed. 22/25 sanity checks passed. Three angles on regenerated matrices differ from the archive. See [protocol](review/RECHECK.md).

### Installation & Test Commands, pip installable with GitHub
```powershell
# Install directly from GitHub (with all backends and test tools)
pip install "cellpca-adapters[all,dev] @ git+https://github.com/l10nnn/cellpca_validation.git#subdirectory=pkg"
# Or from a cloned repository root:
pip install -e "./pkg[all,dev]"
pytest pkg/tests --cov=cellpca_adapters --cov-config=pkg/pyproject.toml
```

---

## 8. Limitations & Conclusion

- Our synthetic contamination setting focuses on one-sided uniform cellwise shifts ($+\gamma\sigma_j$ in 20% of cells); symmetric/two-sided shifts, structured/block contamination, and automatic rank selection ($q$) remain natural extensions.
- [Exploratory Python grid](results/reduced_grid.csv), five seeds per setting at γ=0 and 6 with an extended spectrum. At γ=6 median CellPCA errors to U were 4.28°, 5.12°, 4.25° for p=50, 500, 1000. Fresh R comparisons, within-method R repeatability and evidence of maintainer submissions remain outstanding.

# Final Report: Independent Validation of Cellwise-Robust PCA Tools in Python Against R References

**Course:** High-Dimensional Data Analysis (HDDA), Industrial Track  
**Team:** Team 4  
**Date:** November 26, 2026  
**Code & Artifacts:** `cellpca_validation/`, installable pip package `cellpca-adapters` (`0.1.0`)

---

## 1. Executive Summary

Classical PCA and rowwise-robust methods (`ROBPCA`, `Spherical PCA`) break down under cellwise contamination, where outlying values are scattered across individual entries of a data matrix $X \in \mathbb{R}^{n \times p}$: at 20% cellwise contamination, the probability of a completely clean row is $0.8^{20} \approx 1.15\%$ at $p=20$ and practically zero at $p=200$. In R, the established references are `cellWise::MacroPCA` (Hubert, Rousseeuw, & Van den Bossche, 2019) and `cellPCA` (Centofanti, Hubert, & Rousseeuw, 2024, arXiv:2408.13596). Several Python implementations exist (`robustcov.CellPCA`, `RobPy` with `DDC` and `ROBPCA`, `dfm/pcp`), but no systematic independent validation against the R references had been published.

We completed a full end-to-end validation covering:
1. **Direct pairwise Python vs. R comparison** across 200 synthetic datasets ($n=100$, $p \in \{20, 200\}$, 20% shifted cells, $\gamma \in \{0, 2, 4, 6\}$, 25 seeds), running R strictly as a black box via `Rscript` + CSV (no `rpy2`).
2. **Source-level root-cause investigations** isolating exact defects in `robustcov 0.2.1` and `RobPy 0.0.6`.
3. **Real-dataset validation** on `TopGear`, `Glass`, and `Golub` (up to $72 \times 7129$), explicitly testing real missing values (`NaN`) and zero-variance spectral channels.
4. **Packaging our 6 unified adapters, metrics, synthetic scenarios, runner, and optional black-box R bridge** into a standalone pip package `cellpca-adapters` (`0.1.0`) with **97.61%** test coverage (26/26 passed, zero vendored third-party code).
5. **A data-driven Applicability & Failure Map** cataloging 9 verified failure modes (`F1`–`F9`), a practical decision guide, and reproducible maintainer bug reports.

### Headline Findings
- **`CellPCA (robustcov 0.2.1)` is the only Python tool that scales to high dimensions ($p \in [200, 7129]$) while staying close to R `cellPCA`:** direct pairwise angle $\angle(\hat{V}_{\text{Py}}, \hat{V}_{\text{R}})$ is **3.45°** on synthetic data ($p=200, \gamma=6$), **5.24°** on `Glass` ($180 \times 737$), and **10.75°** (flagging F1 **0.899**) on full `Golub` ($72 \times 7129$) in **3.02 s** — **52× faster** than R `cellPCA` (`157.89 s`) and **3× faster** than R `MacroPCA` (`9.18 s`). However, at low dimension under dense one-sided contamination ($p=20, \gamma=6$), it collapses into a bad local minimum in **18/25** runs (**45.01°** vs. R `cellPCA`) because it initializes with marginal clipping + SVD rather than `MacroPCA`.
- **`RobPy 0.0.6` (`DDC -> ROBPCA`) has two concrete defects:** its default `CellwiseOneStepM` scale estimator inflates scale by **1.83×–1.91×**, driving error to **25.16°–41.17°** at $p=20, \gamma=6$, and `_get_predicted_values()` hardcodes `>= 0.5` instead of `self.min_correlation`. Switching to `OneStepWrapping()` cuts error to **4.51°** (**2.41°** vs. R `cellWise::DDC -> ROBPCA`, Jaccard flag overlap **0.972**). Due to its pure-Python $O(p^2)$ loop without `fastDDC`, RobPy `DDC` times out (`>60 s`) for all $p \ge 500$.
- **Critical real-world edge-case failures:** on `TopGear` with 95 real `NaN`s, `Spherical PCA (RobPy)` hangs indefinitely (`>60 s`) and `PCP (dfm/pcp)` fails silently (**80.07°** vs. R `MacroPCA`). Both failure modes are guarded upfront in `cellpca-adapters`.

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
   where $Q_V, Q_U$ are orthonormal QR bases. The metric is invariant to column ordering, sign flips, loading scale, and in-subspace rotations. We report both error against ground truth $\theta_{\max}(\hat{V}, U)$ (synthetic) and **direct pairwise disagreement** $\theta_{\max}(\hat{V}_{\text{Py}}, \hat{V}_{\text{R}})$ on identical matrices $X$ (synthetic and real).
2. **Cellwise outlier flagging agreement:** Precision, Recall, F1, and Jaccard overlap against ground-truth contamination masks (synthetic) and against R `MacroPCA` / `cellPCA` flags (real datasets).

### 2.3. Synthetic Setting and Methodological Check D1 (`MacroPCA` Scaling)
Our generator (`scenarios/paper_setting.py`) approximates Centofanti et al. (2024): $n = 100$, $p \in \{20, 200\}$, random orthonormal $O$, eigenvalues $(9.57, 6.70, 0.11, 0.10, \dots)$ for $p=20$ and $(104.88, 73.42, 0.11, 0.10, \dots)$ for $p=200$, true subspace $U = O_{:,1:2}$. Independently with probability 20%, each cell receives a shift $+\gamma \sigma_j$ for $\gamma \in \{0, 2, 4, 6\}$ across 25 seeds (`1000..1024`).

**Sensitivity check (`MacroPCA` `scale = FALSE` vs. `TRUE`, `results/macropca_scale_check.csv`, 25 seeds):** Because the true subspace $U$ belongs to the unscaled covariance $\Sigma$, enabling `MacroPCA`'s default `scale = TRUE` estimates the correlation subspace instead. Even on clean data ($\gamma = 0$), `scale = TRUE` yields median error **23.85°** ($p=20$) and **22.72°** ($p=200$), compared to **3.96°** and **3.62°** with `scale = FALSE` (pairwise angle **23.07° / 22.52°**). Using `scale = FALSE` for synthetic comparisons is therefore empirically validated.

---

## 3. Synthetic Benchmark: Direct Pairwise Python vs. R Validation

All 400 R reference fits (`200 MacroPCA + 200 cellPCA`) reproduced our stored `results/angles_raw_r.csv` with a maximum absolute discrepancy of `0.00e+00°`. Full results are stored in `results/py_vs_r_summary.csv` (2,600 raw pairwise rows in `results/py_vs_r_angles_raw.csv`).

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
Fresh runs with `robustcov 0.2.1` confirmed the earlier `0.2.0` lead (`results/robustcov_021_diagnostic.csv`): at $p=20, \gamma=6$, the median error is **45.92°**, with stark bimodality (IQR **7.34°–52.52°**).
- **Casewise-weight ablation (`case_b = 100, case_c = 200`):** produced identical numbers to 3 decimal places (`med_case_weight = 1.0`), ruling out rowwise downweighting as the cause.
- **Root cause — initialization:** unlike the authors' R implementation (which initializes via `MacroPCA`), `CellwiseRobustPCA._initialize()` applies marginal $\pm 2.5\hat{\sigma}_j$ clipping followed by standard SVD. Under 20% positive shifts at $p=20, \gamma=6$, this initializer starts at a median angle of **46.18°** from $U$, inflating the fixed `residual_scales_`. Non-convex IRLS recovers the true subspace in only **7/25** seeds (median **5.02°**), while **18/25** seeds remain trapped in a poor local minimum (median **49.19°**). At $p=200$, the stronger signal eigenvalues ($104.88, 73.42$) keep the initial SVD close enough for 25/25 runs to converge cleanly (**5.04°**, flagging F1 **0.995**).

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
| **`Spherical PCA (RobPy)`** | 9.65° (`0.00 s`) | **`HANG >60s` (`NaN`)** | 12.12° vs MP (`0.12 s`) | 11.50° (`0.11 s`) | 81.00° (`0.04 s`) | 88.51° (`22.20 s`) |
| **`PCA (scikit-learn)`** | 81.02° (`0.00 s`) | `ValueError` (`NaN`) | 17.66° vs MP (`0.00 s`) | 6.78° (`0.00 s`) | 77.89° (`0.01 s`) | 76.45° (`0.01 s`) |

*\*`PCP` did not converge within 300 iterations on `Glass` (`WARNING: convergence not reached`).*

**`TopGear` Cellwise Flag Audit (`results/topgear_flagged_comparison.csv`):** All 4 cellwise-robust methods unanimously flagged the canonical outliers from the `cellWise` vignette: `BMW i3` (`MPG = +24.88σ`), `Chevrolet Volt` / `Vauxhall Ampera` (`MPG = +11.12σ`), `Bugatti Veyron` (`Price = +6.24σ`, `Length`), `Pagani Huayra` (`Price = +6.00σ`), `Renault Twizy` (5 features), `Aston Martin Cygnet` (`Length`, `Price`), and `Ssangyong Rodius` (`Acceleration`, known `0.0` data-entry error).

---

## 6. Applicability & Failure Map and Decision Guide

![Applicability and Failure Map across synthetic and real regimes](results/fig_applicability_map.png)

### Practical Tool-Selection Guide
- **High-dimensional data ($p \ge 200$, `Glass`, `Golub`):** Use **`CellPCA (robustcov 0.2.1)`** (34×–83× faster than R `cellPCA` with strong subspace & flag agreement) or **R `MacroPCA(fastDDC = TRUE)`**. Avoid `RobPy DDC` ($O(p^2)$ timeout) and rowwise methods (`ROBPCA` / `Spherical PCA`).
- **Low-dimensional data ($p \lesssim 50$) with dense (~20%) cellwise contamination:** Use **`DDC(OneStepWrapping) -> ROBPCA`** (`get_adapter("ddc_wrap")` in `cellpca-adapters`) or R `cellPCA` / `MacroPCA`. Avoid default `RobPy DDC` (scale inflation) and `robustcov.CellPCA` (initialization local minima).
- **Data with real missing values (`NaN`):** Use `CellPCA (robustcov 0.2.1)` or `DDC(wrap) -> ROBPCA`; never pass raw `NaN`s into `Spherical PCA (RobPy)` (hang) or `PCP (dfm/pcp)` (silent 80° failure).
- **Raw spectral/sparse matrices with zero-variance columns:** Pre-filter constant columns (equivalent to `cellWise::checkDataSet`) before running `RobPy DDC` or R `cellPCA`.

The full 9-entry failure catalog (`F1`–`F9`) and maintainer bug reports for `RobPy` (3 issues) and `robustcov` (1 issue) are recorded in `results/failure_catalog.csv` and `results/APPLICABILITY_REPORT.md`.

---

## 7. Deliverable Package (`cellpca-adapters 0.1.0`) & Reproducibility

`cellpca_validation/pkg/` provides a standalone PEP 621 pip package (`setuptools`, `src`-layout) containing **exclusively our own code** (third-party packages are external/optional dependencies; unlicensed code — `dfm/pcp` and authors' `cellPCA_code.R` — is never bundled; R is invoked strictly as a black box via `Rscript` + CSV):

- **Unified contract:** `BasePCAAdapter` / `FitResult(method, loadings, seconds, cell_flags, metadata)` plus callable `adapter(X, q) -> (p, q)`.
- **6 unified adapters:** `PCAAdapter`, `ROBPCAAdapter`, `SphericalPCAAdapter` *(upfront `NaN` guard)*, `DDCRobPCAAdapter` *(exposing `scale_estimator="wrapping"` and `patch_min_correlation=True`)*, `CellPCARobustcovAdapter`, and `PCPAdapter` *(upfront `NaN` guard + SHA-256 verification)*.
- **Validation toolkit:** `metrics.py`, `scenarios.py`, `r_bridge.py` (`RReferenceAdapter`), and `runner.py`.
- **Verification:**
  - Clean wheel & sdist build with zero warnings (`cellpca_adapters-0.1.0-py3-none-any.whl`, `.tar.gz`).
  - `pytest`: **26/26 passed**, **97.61%** statement + branch coverage (`fail_under = 80`).
  - Verified live from an external directory across all 8 Python adapter configurations and live against `Rscript.exe` (`MacroPCA`: 5.67°, F1=0.954; `cellPCA`: 4.62°, F1=0.994).
  - Repository integrity checks: `review/sanity_checks.py` (**25/25 passed**), `slides/check_numbers.py` (**unverified numbers: none**).

### Installation & Test Commands
```powershell
pip install -e "./cellpca_validation/pkg[all,dev]"
pytest cellpca_validation/pkg/tests --cov=cellpca_adapters --cov-config=cellpca_validation/pkg/pyproject.toml
```

---

## 8. Limitations & Conclusion

- Our synthetic contamination setting focuses on one-sided uniform cellwise shifts ($+\gamma\sigma_j$ in 20% of cells); symmetric/two-sided shifts, structured/block contamination, and automatic rank selection ($q$) remain natural extensions.
- All project milestones are complete: Python cellwise-robust PCA tools have been independently validated against R references on both synthetic and real datasets, concrete root causes of failures in `robustcov` and `RobPy` have been isolated, and the adapters plus validation suite have been packaged with 97.61% test coverage alongside an empirical applicability and failure map.

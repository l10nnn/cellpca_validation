# Cellwise-Robust PCA Validation & `cellpca-adapters`

**HDDA Course Project — Industrial Track (Team 4)**  
Independent validation of Python cellwise-robust PCA implementations against R references (`cellWise::MacroPCA` and the authors' `cellPCA` code), packaged with unified adapters, safety guards, automated unit tests, and an empirical applicability & failure map.

---

## Overview

Classical PCA and rowwise-robust PCA (`ROBPCA`, `Spherical PCA`) break down when outliers corrupt individual cells rather than entire rows: at 20% cellwise contamination, only $0.8^{20} \approx 1.15\%$ of rows remain clean at $p = 20$ and practically none at $p = 200$. While R provides mature cellwise-robust references (`cellWise::MacroPCA` and Centofanti et al.'s `cellPCA`), Python users face fragmented APIs, incompatible loading orientations, undocumented edge-case failures, and no cross-language validation against R.

This repository delivers:
1. **`cellpca-adapters` (`0.1.0`)** — an installable Python package (`pkg/`) providing a unified `BasePCAAdapter` / `FitResult` contract across 6 Python PCA backends plus an optional black-box R CLI bridge (`Rscript` + CSV, no `rpy2`).
2. **Pairwise Python vs. R validation** across 200 synthetic datasets ($n=100$, $p \in \{20, 200\}$, 20% shifted cells, $\gamma \in \{0, 2, 4, 6\}$, 25 seeds) plus extended Python diagnostics ($p \in \{50, 500, 1000\}$ and paired initialization ablations).
3. **Real-dataset validation** on `TopGear` (with and without real `NaN`s), `Glass` (raw with 13 zero-variance channels and cleaned), and `Golub` microarray ($72 \times 500$ and full $72 \times 7129$).
4. **Applicability & Failure Map** (`results/fig_applicability_map.png`, `results/failure_catalog.csv`) and reproducible maintainer bug notes for `RobPy` and `robustcov`.

---

## Tool Comparison & Unified Adapters

| Backend / Reference | Cellwise Robust | Native `NaN` | High-$p$ ($p \ge 500$) | Adapter (`cellpca-adapters`) | Key Findings / Safety Guards |
|---|:---:|:---:|:---:|---|---|
| **R `cellPCA`** (authors' code) | Yes | Partial* | Slow (`157.9s` at $p=7129$) | `RReferenceAdapter("cellpca")` | Reference; requires `checkDataSet()` on raw NAs / 0-var cols |
| **R `cellWise::MacroPCA`** | Yes | Yes | Fast (`9.2s` at $p=7129$) | `RReferenceAdapter("macropca")` | Reference; use `scale=FALSE` for unscaled covariance $\Sigma$ |
| **`robustcov` (`CellPCA 0.2.1`)** | Yes | Yes | Fast (`3.0s` at $p=7129$) | `get_adapter("cellpca")` | Strong at high-$p$ (`3.45°` at $p=200$, `5.24°` on `Glass`); initialization-sensitive at $p=20, \gamma=6$ |
| **`RobPy` (`DDC -> ROBPCA`)** | Yes | Yes | Timeout (`>60s`, $O(p^2)$) | `get_adapter("ddc_wrap")` | Default scaler inflates scale `1.91×`; `OneStepWrapping` fixes $p=20, \gamma=6$ (`4.51°`); `patch_min_correlation=True` works around hardcoded `0.5` |
| **`dfm/pcp` (`PCP`)** | Bounded | No (silent fail) | Moderate (`13.3s` at $p=7129$) | `PCPAdapter` | Different estimand (L+S); upfront `NaN` guard prevents silent `80.1°` corruption; SHA-256 verified |
| **`RobPy` (`ROBPCA`)** | No (rowwise) | No | Fast (`0.10s`) | `get_adapter("robpca")` | Breaks down under dense cellwise shifts (`25.3°` at $p=200$, `80.5°` on `Golub`) |
| **`RobPy` (`Spherical PCA`)** | No (rowwise) | No (timeout) | Moderate (`22.2s`) | `get_adapter("spca")` | Upfront `NaN` guard prevents `>60s` timeout observed on incomplete `TopGear` |
| **`scikit-learn` (`PCA`)** | No | No | Instant (`0.01s`) | `get_adapter("pca")` | Classical non-robust baseline |

*\*R `cellPCA` supports missing values after `cellWise::checkDataSet()` drops rows/columns exceeding the NA fraction threshold.*

---

## Repository Structure

```text
cellpca_validation/
├── README.md                        # Project overview & reproduction guide (this file)
├── requirements.txt                 # Pinned Python dependencies for benchmark scripts
├── VERSIONS.md                      # Environment provenance and third-party SHA-256 records
├── pkg/                             # Installable pip package: cellpca-adapters (0.1.0)
│   ├── pyproject.toml               # PEP 621 build config, extras [robpy,robustcov,pcp,all,dev]
│   ├── README.md                    # Package API & quickstart
│   ├── src/cellpca_adapters/        # Unified adapters, metrics, scenarios, r_bridge, runner
│   └── tests/                       # 27 automated pytest unit tests (97.31% branch coverage)
├── examples/
│   └── worked_example_topgear.py    # Runnable real-world worked example (~3s, no R needed)
├── adapters/                        # Standalone benchmark adapter functions
├── scenarios/                       # Synthetic paper-setting data generator
├── r_bridge/                        # Black-box Rscript + CSV runners & real-dataset scripts
├── review/                          # Independent audit, conformance, replay & sanity checks
├── results/                         # Persisted CSV tables, figures, and Applicability Report
└── build_applicability_map.py       # Rebuilds applicability_matrix.csv, failure_catalog.csv, heatmap
```

---

## Installation

### 1. Install the `cellpca-adapters` package

**Directly from GitHub (recommended):**
```bash
pip install "cellpca-adapters[all,dev] @ git+https://github.com/l10nnn/cellpca_validation.git#subdirectory=pkg"
```

**From a local clone or archive root (Python 3.11–3.13):**
```bash
python -m venv .venv
# Windows (PowerShell): .venv\Scripts\Activate.ps1
# Linux/macOS:          source .venv/bin/activate

pip install -r requirements.txt
pip install -e "./pkg[all,dev]"
```

### 2. Optional R reference environment (only needed to re-run R benchmarks)

R is used strictly as a black box via `Rscript` + CSV (no `rpy2`, no R code copied into Python):
```r
install.packages(c("cellWise", "RobStatTM", "rrcov", "robustHD"))
```
For the authors' `cellPCA` reference, download `cellpca_r_code_and_example_script.zip` from the [KU Leuven Robust Statistics Software page](https://wis.kuleuven.be/statdatascience/robust/software) and unpack `cellPCA_code.R` under `vendor/r_cellpca_download/extracted/cellPCA_R_code_and_example_script/cellPCA_code.R` (see `VERSIONS.md` for SHA-256 verification).

---

## Worked Example (No R Required, ~3 Seconds)

Run the self-contained worked example on the real-world `TopGear` dataset (bundled in `RobPy`, with real missing values) plus a synthetic contamination check:

```bash
python examples/worked_example_topgear.py
```

This demonstrates native `NaN` handling (`CellPCA`, `DDC(wrap)`) on the canonical `296×11` (`95` real `NaN`s) `TopGear` matrix, upfront `NaN` safety guards (`Spherical PCA`, `ROBPCA`, `PCA`), unanimous detection of iconic `TopGear` cellwise outliers (`BMW i3`, `Chevrolet Volt`, `Bugatti Veyron`, `Renault Twizy`, etc.), classical PCA breakdown (`81.7°` vs. Python `CellPCA`; `81.0°` vs. R `cellPCA`), and the `OneStepWrapping` fix at $p=20, \gamma=6$.

## Quickstart Example

```python
import numpy as np
from cellpca_adapters import (
    get_adapter,
    evaluate_on_dataset,
    largest_principal_angle,
    cell_flag_metrics,
)
from cellpca_adapters.scenarios import generate_with_mask

# 1. Generate a contaminated dataset (n=100, p=20, 20% cells shifted by +6*sigma_j)
X, U, _, mask = generate_with_mask(p=20, gamma=6.0, seed=1000)

# 2. Compare adapters under a single unified contract
adapters = [
    get_adapter("pca"),
    get_adapter("robpca"),
    get_adapter("ddc"),          # RobPy default scaler
    get_adapter("ddc_wrap"),     # RobPy DDC with OneStepWrapping (recommended for low-p)
    get_adapter("cellpca"),      # robustcov CellPCA
]
results = evaluate_on_dataset(
    X, adapters, q=2, true_subspace=U, true_flags=mask, dataset_name="p20_g6_s1000"
)
print(results[["method", "status", "seconds", "angle_vs_truth", "f1_vs_truth"]])

# 3. Native NaN support vs. upfront NaN safety guards
X_na = X.copy()
X_na[0, 0] = np.nan
res_cellpca = get_adapter("cellpca").fit(X_na, q=2)  # succeeds natively
# get_adapter("spca").fit(X_na, q=2)                 # raises ValueError instead of timing out
```

---

## Running Tests & Reproducing Results

### 1. Automated Unit Tests & Coverage ($\ge 80\%$ target)
```bash
pytest pkg/tests --cov=cellpca_adapters --cov-config=pkg/pyproject.toml
```
Expected: **27 passed**, **97.31%** statement + branch coverage (verified in `review/RECHECK.md`).

### 2. Independent Audit & Integrity Checks
```bash
python -m review.conformance
python -m pytest review/test_audit.py
python build_applicability_map.py
```

### 3. Reproducing Benchmarks & Real Datasets (No Raw Data Bundled)
Raw external datasets are intentionally excluded from git/archives and downloaded on demand:
- **TopGear** (`296×11` with 95 NAs; `245×11` complete): from CRAN package `robustHD` (preprocessed via `cellWise::checkDataSet`).
- **Glass** (`180×750` raw; `180×737` clean): EPXMA glass spectra from CRAN package `cellWise` (`data_glass`).
- **Golub** (`72×7129`, 47 ALL / 25 AML): fetched from [OpenML dataset 45090](https://www.openml.org/d/45090).

```bash
# Synthetic Python + R pairwise comparison
python r_bridge/compare_py_vs_r.py --r-only --seeds 25
python r_bridge/compare_py_vs_r.py --skip-r --seeds 25
python r_bridge/make_py_vs_r_figure.py

# Diagnostics (RobPy DDC vs R cellWise::DDC, MacroPCA scaling, robustcov 0.2.1)
python r_bridge/diagnose_ddc.py --ps 20 --gammas 0 2 4 6 --seeds 10
python r_bridge/check_macropca_scale.py --seeds 25
python r_bridge/diagnose_robustcov.py --seeds 25

# Real datasets (export TopGear, Glass, Golub -> run R & Python -> plot)
python r_bridge/export_real_data.py
python r_bridge/run_real_datasets.py --r-only
python r_bridge/run_real_datasets.py --skip-r --py-timeout 60
python r_bridge/make_real_data_figure.py

# Rebuild applicability heatmap & failure catalog from persisted CSVs
python build_applicability_map.py
```

---

## Applicability & Failure Map

![Applicability and Failure Map](results/fig_applicability_map.png)

For full tables, root-cause diagnostics, and maintainer bug reports (`RobPy 0.0.6` and `robustcov 0.2.1`), see:
- [results/APPLICABILITY_REPORT.md](results/APPLICABILITY_REPORT.md)
- [review/RECHECK.md](review/RECHECK.md)
- `Team4_Report.pdf` (submitted alongside this code archive)

---

## Licensing & Third-Party Code Policy

- **Our code** (`cellpca-adapters`, benchmark scripts, tests): MIT License.
- **External Python libraries** (`scikit-learn`, `robpy`, `robustcov`, `fbpca`) are declared strictly as external/optional dependencies and are never vendored.
- **Unlicensed third-party code** (`dfm/pcp` `pcp.py` and the authors' `cellPCA_code.R`) is **not** included in this repository or in `cellpca-adapters`; `PCPAdapter` verifies pinned SHA-256 checksums before loading a local copy, and `RReferenceAdapter` invokes user-installed R strictly as an external CLI process.

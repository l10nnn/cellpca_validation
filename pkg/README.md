# `cellpca-adapters`

Unified Python adapters, synthetic contamination scenarios, subspace/flagging metrics, and an optional black-box R CLI bridge (`Rscript` + CSV, no `rpy2`) for independent validation of cellwise-robust PCA tools (HDDA Industrial Track, Team 4).

## Design & Licensing Principles

- **Own code only:** third-party Python packages (`scikit-learn`, `robpy`, `robustcov`) are external dependencies, never vendored or redistributed inside this package.
- **No unlicensed third-party code bundled:** `dfm/pcp` (`pcp.py`) and the authors' R `cellPCA_code.R` are not included in this package.
- **Black-box R bridge:** `RReferenceAdapter` invokes a user-installed `Rscript` binary via CSV exchange in an ASCII-safe temporary directory, with zero `rpy2` linkage and zero copied R code.
- **Safety guards from empirical validation:**
  - `SphericalPCAAdapter` rejects `NaN` inputs cleanly (avoiding an infinite hang observed in `robpy.pca.PCALocantore` on `TopGear`).
  - `PCPAdapter` rejects `NaN` inputs cleanly (avoiding silent non-convergence / ~80° corrupted subspaces).
  - `DDCRobPCAAdapter` supports `scale_estimator="wrapping"` (`OneStepWrapping`, matching `cellWise::DDC`) and `patch_min_correlation=True` (working around a hardcoded `0.5` correlation threshold in `robpy 0.0.6`).

## Installation

```bash
# Editable install with all optional backends and dev/test tools
pip install -e "./cellpca_validation/pkg[all,dev]" --no-build-isolation
```

## Quickstart

```python
from cellpca_adapters import get_adapter, largest_principal_angle
from cellpca_adapters.scenarios import generate_with_mask

X, U, _, mask = generate_with_mask(p=20, gamma=6.0, seed=1000)

adapter = get_adapter("ddc_wrap")
res = adapter.fit(X, q=2)
print("angle vs truth:", largest_principal_angle(res.loadings, U))
print("flagged cells:", int(res.cell_flags.sum()))
```

## Running Tests & Coverage

```bash
pytest cellpca_validation/pkg/tests --cov=cellpca_adapters --cov-report=term-missing
```

# Итоговая карта применимости и отказов методов (HDDA, Команда 4)

Все значения в этом отчёте извлечены напрямую из воспроизводимых CSV-таблиц в `cellpca_validation/results/` (`py_vs_r_summary.csv`, `ddc_diagnostic.csv`, `robustcov_021_diagnostic.csv`, `macropca_scale_check.csv`, `real_datasets_summary.csv`).

![Applicability and Failure Map](fig_applicability_map.png)

## 1. Практическая матрица выбора инструмента (Decision Guide)

| Сценарий / характеристики данных | Рекомендуемый инструмент | Чего избегать и почему |
|---|---|---|
| **Высокая размерность ($p \ge 200$, $p > n$, напр. `Glass`, `Golub`)** | **`CellPCA (robustcov 0.2.1)`** (Python, 0.08–3.02 s) или **R `MacroPCA` (`fastDDC=TRUE`)** | `RobPy DDC` упирается в таймаут >60 s уже при $p = 500$; `PCA`/`ROBPCA`/`Spherical PCA`/`PCP` дают 76°–89° на `Golub` |
| **Низкая размерность ($p \lesssim 50$) с плотной ячеечной порчей (~20%)** | **`DDC(OneStepWrapping) -> ROBPCA`** (`get_adapter('ddc_wrap')`, 4.51° при $p=20, \gamma=6$) или **R `cellPCA` / `MacroPCA`** | `CellPCA (robustcov 0.2.1)` проваливается в локальный минимум в 18/25 запусков (45.0° от R `cellPCA`); дефолтный `RobPy DDC` завышает шкалу в 1.91× (25.2°–41.9°) |
| **Данные с реальными пропусками (`NaN`, как `TopGear`)** | **`CellPCA (robustcov 0.2.1)`** (0.05 s, 7.35° от R `MacroPCA`) или **`DDC(wrap) -> ROBPCA`** (6.85°) | `Spherical PCA (RobPy)` **зависает >60 s**; `PCP (dfm/pcp)` даёт **тихий отказ (80.07°)**; `PCA` и `ROBPCA` требуют предимпутации |
| **Сырые спектральные данные с нулевыми каналами (`Glass` raw)** | **`R MacroPCA`** (автоматический `checkDataSet`) или **`CellPCA (robustcov 0.2.1)`** после проверки масштабов | `RobPy DDC` падает с `ValueError (<=3 unique values)`; авторский `R cellPCA` требует предварительного `checkDataSet()` |
| **Нужно подпространство нестандартизованной ковариации $\Sigma$** | Явно передавать `scale = FALSE` в `R MacroPCA` | По умолчанию `MacroPCA(scale = TRUE)` оценивает корреляционное подпространство: даже на чистых данных ($p=20, \gamma=0$) ошибка 23.85° против 3.96° при `scale = FALSE` |

## 2. Каталог выявленных режимов отказов (Failure Catalog)

| ID | Инструмент | Режим | Тип отказа | Измеренное подтверждение | Причина / обход |
|---|---|---|---|---|---|
| **F1** | CellPCA (robustcov 0.2.1) | Low-p heavy cellwise contamination (p=20, gamma=4..6, 20% cells) | Local-minimum collapse (initialization) | p=20, gamma=6: median angle vs R cellPCA = 45.01 deg (IQR 5.56-52.70 deg, pass<=5deg=20%); vs p=200: 3.45 deg (pass<=10deg=100%) | Safe for high-p (p>=200, Glass, Golub) and real TopGear (~4% outliers); avoid on low-p data with dense (~20%) one-sided cell shifts or initialize with DDC(OneStepWrapping). |
| **F2** | DDC->ROBPCA (RobPy 0.0.6 default) | Cellwise contamination (p=20, gamma=4..6; p=200, gamma=4..6) | Scale inflation in default CellwiseOneStepM | p=20, gamma=6 (10 seeds): scale_ratio=1.91x, recall=0.881, angle=25.16 deg; with OneStepWrapping: scale_ratio=1.44x, recall=0.993, angle=4.51 deg | Pass scale_estimator=OneStepWrapping() (exposed as get_adapter('ddc_wrap') in cellpca-adapters). |
| **F3** | RobPy DDC (robpy 0.0.6) | Any call with min_correlation < 0.5 | Implementation bug (hardcoded constant) | p=20, gamma=4: unpatched min_correlation=0.3 gives 31.35 deg (bit-identical to default 0.5); patched + OneStepWrapping drops error to 18.42 deg | Use DDCRobPCAAdapter(patch_min_correlation=True) in cellpca-adapters; report upstream to RobPy. |
| **F4** | RobPy DDC (default & wrapping) | High-dimensional data (p >= 500: Golub-500, Glass p=737, Golub p=7129) | O(p^2) scalability timeout | Timeout (>60s) on golub_top500 (timeout (>60s)), glass_clean (p=737), and golub_full (p=7129); p=200 already ~40s/run | Restrict RobPy DDC to p <= 200; for p >= 500 use CellPCA (robustcov) or R MacroPCA(fastDDC=TRUE). |
| **F5** | RobPy DDC (default & wrapping) | Raw spectral data with zero-variance channels (Glass raw, 180x750) | Explicit crash on low-cardinality columns | glass_raw: error: ValueError: Columns with less than 3 unique values are not supported. | Pre-filter zero-scale / near-constant columns (equivalent to cellWise::checkDataSet) before DDC. |
| **F6** | Spherical PCA (RobPy PCALocantore) | Data with missing values (TopGear, 296x11, 95 NAs) | Infinite hang on NaN input | topgear_scaled_na: timeout (>60s) (60.0s vs 0.00s on complete TopGear) | Guarded upfront in cellpca_adapters.SphericalPCAAdapter (supports_nan=False -> immediate ValueError). |
| **F7** | PCP (dfm/pcp) | Missing values (TopGear NA) & spectral data (Glass) & covariance subspace | Silent NaN corruption + estimand mismatch + slow convergence | topgear_scaled_na: silent non-convergence -> 80.07 deg vs R MacroPCA; synthetic p=200 gamma=6 plateaus at 6.89 deg vs U (different estimand); Glass non-convergent at maxiter=300 | Guarded against NaN in cellpca_adapters.PCPAdapter; treat PCP as a bounded-error baseline, not a covariance PCA replacement. |
| **F8** | ROBPCA / Spherical PCA / PCA | Dense cellwise contamination (synthetic gamma=6) & Golub microarray | Breakdown under cellwise outliers (expected by theory) | ROBPCA at p=200 gamma=6: 25.28 deg vs R cellPCA; Golub-Full: 80.47 deg vs R cellPCA | Use cellwise-robust methods (CellPCA, MacroPCA, or DDC(OneStepWrapping)->ROBPCA for p<=200). |
| **F9** | R cellPCA (authors' code) | Unfiltered datasets with >50% NA row (TopGear 296x11) or zero-var cols (Glass raw) | Strict input refusal (by design) | Refuses topgear_scaled_na (Ford Mondeo has 6/11 NAs) and glass_raw (13 zero-var cols) with explicit checkDataSet() error; runs cleanly once filtered. | Run cellWise::checkDataSet(X)$remX first; note runtime reaches 157.9s on Golub (72x7129). |

## 3. Воспроизводимые баг-репорты для мейнтейнеров

1. **`RobPy` (`robpy 0.0.6`, 3 находки):**
   - *Hardcoded correlation cutoff:* в `robpy/outliers/ddc.py:_get_predicted_values()` захардкожено `np.abs(r) >= 0.5` вместо `self.min_correlation` (параметр `min_correlation < 0.5` не работает).
   - *Default scale inflation:* `CellwiseOneStepM` использует `Huber(b=2.5)` с `delta=0.845` (несогласованно с $\mathbb{E}[\min(Z^2, 2.5^2)] = 0.9675$), что раздувает оценку шкалы в 1.83×–1.91× при 20% ячеечных выбросах. Замена на `OneStepWrapping()` восстанавливает согласие с R `cellWise::DDC` (Jaccard флагов 0.972, угол 2.41°).
   - *NaN hang in `PCALocantore`:* `PCALocantore.fit(X)` зависает (>60 s) при наличии `NaN` в `X` вместо `ValueError` (в нашем пакете `cellpca-adapters` закрыто upfront-проверкой).
2. **`robustcov` (`robustcov 0.2.1`, 1 находка):**
   - *Low-p initialization local minimum:* `CellwiseRobustPCA._initialize()` использует маргинальный клиппинг $\pm 2.5\hat{\sigma}_j$ + SVD вместо `MacroPCA`. При $p=20, \gamma=6$ старт находится в ~46° от истинного подпространства и 18/25 запусков застревают в локальном минимуме (медиана 45.92° против 4.05° у R `cellPCA`), тогда как при $p=200$ и на `Glass`/`Golub` (`p=7129`) метод работает отлично и в 34×–83× быстрее R `cellPCA`.

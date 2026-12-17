# Final Defense Script, 2-Minute Live Demo Runbook & Q&A Prep — Team 4

- **Deck:** `Team4_Slides.pdf` (10 slides, 16:9, uploaded separately to Moodle before the session)
- **Total Target Time:** **9 min 15 sec** (strict requirement: 8–10 min talk + 4–5 min Q&A)
- **Speaker Flow (only 2 handoffs, zero ping-pong):**
  1. **Dinara Bairamgazieva** — Slides 1–3 (~2 min 15 sec): Title, Problem & Gap, Existing Tools Comparison
  2. **Lev Lesnoi** — Slides 4–7 (~4 min 20 sec): Architecture & Math, Synthetic Benchmark, Real Datasets, **2-Minute Live Demo**
  3. **Semen Vashurin** — Slides 8–10 (~2 min 40 sec): Root-Cause Diagnostics, 14-Regime Applicability Map, Limitations & Takeaways

> **Правило профессора:** Каждый участник должен быть готов ответить на технические вопросы по **любой** части проекта, а не только по своим слайдам. Прочитайте раздел **Q&A Prep** внизу целиком всей командой перед защитой!

---

## Part 1 — Dinara Bairamgazieva (Slides 1–3, ~2:15)

### Slide 1 — Title (0:00 – 0:25)
> "Good afternoon everyone. We are Team 4 on the Industrial Track — Dinara, Lev, and Semen.
> Our project is an independent validation and unified packaging of cellwise-robust PCA tools in Python, benchmarked against the R reference implementations `cellWise::MacroPCA` and the authors' `cellPCA`.
> In short, we ran over 200 synthetic and real-world benchmarks up to `p = 7,129`, isolated 9 concrete failure modes, and packaged the validated adapters with safety guards into an installable Python library, `cellpca-adapters`, with 27 automated tests and 97.3% branch coverage."

### Slide 2 — Problem & Motivation (0:25 – 1:20)
> "Why does this matter? In high-dimensional data — such as gene microarrays, spectroscopy, or industrial sensors — corruption rarely affects an entire observation at once. Instead, individual **cells** get corrupted.
> Under 20% cellwise contamination, the probability that a row is completely clean is `(1 - 0.20)^p`. At `p = 20`, only **1.15%** of rows are clean; at `p = 200`, effectively **zero** rows are clean. Because every row contains bad cells, both classical PCA and rowwise robust methods like ROBPCA and Spherical PCA break down.
>
> In R, practitioners have mature gold-standard references: `cellWise::MacroPCA` and the 2024 `cellPCA` algorithm. In Python, however, `scikit-learn` declined to add robust PCA to core, and the existing third-party libraries — `robustcov`, `RobPy`, and `dfm/pcp` — ship **zero** cross-language tests comparing subspaces or cell flags against R, expose incompatible APIs, and hide undocumented failure modes on missing values and high dimensions.
>
> To close this gap for Python practitioners and library maintainers, we deliver two things: an installable, safety-guarded pip package `cellpca-adapters`, and a rigorous pairwise validation and failure map against R."

### Slide 3 — Existing Tools Comparison (1:20 – 2:15)
> "Here is our empirical comparison across all tools we evaluated. Notice that **no single existing Python library covers all regimes safely**:
> - `robustcov` CellPCA is compiled in C++ and runs in **3.0 seconds** on full Golub (`p = 7,129`), 52× faster than R `cellPCA` — but at low dimension `p = 20, γ = 6`, its default initialization diverges by **45.0°**.
> - `RobPy` DDC→ROBPCA works natively with NaNs at low `p`, but its default scale estimator inflates scale by **1.91×**, it has a hardcoded `0.5` correlation cutoff, and its pure-Python quadratic loop times out past 60 seconds once `p >= 500`.
> - `dfm/pcp` targets a different low-rank-plus-sparse estimand and **silently returns an 80.1° error** when given NaNs.
> - Rowwise `RobPy` ROBPCA and Spherical PCA break down on cellwise shifts — and Spherical PCA hangs past 60 seconds on NaNs.
>
> Our MIT-licensed `cellpca-adapters` package wraps these backends behind one unified contract, adds upfront NaN guards, ships our `ddc_wrap` fix, and connects to R strictly as a black-box CLI subprocess over CSV — with zero `rpy2` GPL linkage and zero copied R code.
> I'll now hand over to Lev for the architecture, benchmark results, and live demo."

---

## Part 2 — Lev Lesnoi (Slides 4–7, ~4:20 incl. 2-min Live Demo)

### Slide 4 — Design, Math & Architecture (2:15 – 3:05)
> "Thanks, Dinara. On the left are the three HDDA estimands we compare: double-wrapping `cellPCA`, which optimizes a nested cellwise and rowwise M-scale via IRLS; two-stage `MacroPCA` and `DDC→ROBPCA`, which flag and impute outlying cells before fitting ROBPCA; and `PCP`, which minimizes nuclear norm plus L1 norm.
>
> To compare estimated subspaces `V` against either the true basis `U` or an R reference, we use the **largest principal angle** `θ_max ∈ [0°, 90°]`, which is invariant to sign flips, scale, and orthogonal rotations. For numerical stability, we delegate this to `scipy.linalg.subspace_angles`, which uses residual sines rather than naive `arccos(σ_min)` — eliminating catastrophic cancellation below `10^-8` radians.
>
> On the right is our `cellpca-adapters` v0.1.0 architecture. Every method implements one `BasePCAAdapter` contract returning a standardized `FitResult` with `p×q` loadings, `n×p` boolean cell flags, pure runtime, and metadata. We include 6 Python adapters with upfront NaN guards, our `ddc_wrap` adapter, and an optional black-box `RReferenceAdapter` with SHA-256 content-hashed caching. The package is pip-installable and backed by 27 unit tests reaching **97.31%** statement and branch coverage."

### Slide 5 — Synthetic Validation (3:05 – 3:50)
> "Moving to our synthetic validation: 200 datasets following Centofanti, Hubert, and Rousseeuw — `n = 100`, `p ∈ {20, 200}`, 20% cellwise shifts from `γ = 0` to `6`, 25 seeds per cell — evaluated **pairwise** against R `cellPCA` on bit-identical matrices.
>
> The figure reveals a striking dimension split:
> - On the right, at `p = 200, γ = 6`, `robustcov` matches R `cellPCA` to **3.45°** median angle — 100% of seeds within 10° — in just **0.08 seconds**, actually tighter than R `MacroPCA` itself at **3.97°**.
> - On the left, at `p = 20, γ = 6`, both `robustcov` (**45.01°**, bimodal IQR `5.6°–52.7°`) and default `RobPy` DDC (**41.91°**) diverge sharply from R.
> - We also verified a critical protocol detail: running R `MacroPCA` with its default `scale=TRUE` targets the correlation matrix and creates a **23.8°** error even on clean `γ = 0` data, versus **4.0°** with `scale=FALSE`."

### Slide 6 — Real-World Datasets & Scalability (3:50 – 4:35)
> "Next, we tested all methods on three real datasets spanning three orders of magnitude in dimension — `TopGear`, `Glass`, and `Golub` — again passing bit-identical CSV matrices to Python and R.
> - On complete `TopGear` (`245×11`), `robustcov` matches R `cellPCA` to **3.05°**, while classical PCA collapses to **81.0°**. Adding 95 real NaNs (`296×11`), `robustcov` stays at **7.35°** against R `MacroPCA`, whereas Spherical PCA times out past 60 seconds and PCP silently degrades to **80.1°**.
> - On `Glass` spectroscopy (`180×737, q = 4`), raw 750 columns with 13 zero-variance channels crash `RobPy` DDC; after dropping constant channels, `robustcov` agrees to **5.24°** in **0.54 seconds**, 34× faster than R.
> - On full `Golub` leukemia microarrays (`72×7,129, q = 2`), **`robustcov` is the only Python cellwise method that scales**: it finishes in **3.02 seconds** versus **157.9 seconds** for R `cellPCA` (**52× faster**), with **0.899** flag F1 and a **10.75°** angle — right above our 10° PASS cutoff, so we label it WARN, yet still much closer than R `MacroPCA` at 25.9°."

### Slide 7 — 2-Minute Live Demo (4:35 – 6:35)

#### Pre-Flight Checklist (сделать ЗА 5 МИНУТ до начала выступления!)
1. Открыть терминал (PowerShell или VS Code Terminal) с увеличенным шрифтом (`16–18 pt`), чтобы аудитория и профессор чётко видели вывод.
2. Перейти в папку `cellpca_validation` и активировать виртуальное окружение:
   ```powershell
   cd "c:\Users\levle\OneDrive\Рабочий стол\HDDA_Project\cellpca_validation"
   ..\.venv\Scripts\Activate.ps1
   ```
3. Проверить один раз заранее, что обе команды проходят без задержек и очистить экран (`cls`), оставив команды в истории стрелкой `↑`:
   - Command 1: `python examples/worked_example_topgear.py` (~3 сек)
   - Command 2: `pytest pkg/tests --cov=cellpca_adapters --cov-config=pkg/pyproject.toml` (~9 сек)
4. **План Б на случай сбоя проектора/терминала:** Все точные числа уже вынесены на 4 карточки Слайда 7 — можно прокомментировать их прямо со слайда без потери темпа.

#### Live Demo Script (~2:00 total)
> **(4:35 — Switch window to Terminal)**
> "Let's see `cellpca-adapters` running live right now on real data and automated tests — completely standalone in Python, with zero R installation required."
>
> **(4:45 — Run Command 1: `python examples/worked_example_topgear.py`)**
> *(Runs in ~3 seconds)*
> "First, our worked example on the canonical **TopGear** automotive dataset (`296×11` with **95 real NaNs** — identical row-for-row to our R benchmark):
> - Look at Section `[2]`: `CellPCA` and `DDC(OneStepWrapping)` fit natively on the missing data in fractions of a second and agree to **6.36°**. Meanwhile, `Spherical PCA`, `ROBPCA`, and `PCA` immediately fail fast with a clear `ValueError` from our NaN safety guards — preventing the 60-second Spherical PCA hang we discovered in raw RobPy.
> - Right below that, look at the **top unanimously flagged cells**: the BMW i3 electric car's MPG at `+25.8σ` under Python `OneStepWrapping` (`+24.9σ` under R `estLocScale` in our report), Chevrolet Volt and Vauxhall Ampera, Bugatti Veyron and Pagani Huayra on Price, and the tiny Renault Twizy on Width, Length, and TopSpeed.
> - In Section `[3]`, on the 245 complete cars, classical PCA diverges by **81.7°** against Python `CellPCA` (**81.0°** against R `cellPCA` on Slide 6), while all robust adapters stay tightly aligned.
> - And in Section `[4]`, on a `p = 20, γ = 6` synthetic stress test, watch our `ddc_wrap` fix in action: default RobPy DDC diverges to **72.4°**, while switching to `get_adapter('ddc_wrap')` drops the error to **6.3°** with **0.984** cell-flag F1."
>
> **(5:45 — Run Command 2: `pytest pkg/tests --cov=cellpca_adapters --cov-config=pkg/pyproject.toml`)**
> *(Runs in ~9 seconds)*
> "Now let's run the full unit test suite with branch coverage.
> *(Point to output as it completes)*
> All **27 unit tests pass** — covering adapter contracts, upfront NaN guards, `OneStepWrapping`, `min_correlation` patching, small-angle `10^-10` radian accuracy, and black-box R CLI parsing — achieving **~97% statement and branch coverage**, well above the 80% industrial target.
>
> **(6:25 — Switch back to Slides, advance to Slide 8)**
> You just saw `ddc_wrap` fix the low-dimensional breakdown live. Now Semen will explain the exact source-level root causes behind both failures and walk us through the 14-regime applicability map."

---

## Part 3 — Semen Vashurin (Slides 8–10, ~2:40)

### Slide 8 — Root-Cause Diagnostics (6:35 – 7:45)
> "Thanks, Lev. Why did `robustcov` diverge at `p = 20, γ = 6` and why did default `RobPy` DDC fail? We audited the source code of both libraries and ran controlled experiments.
>
> On the left, for `robustcov 0.2.1`: first, we ruled out row-weight tuning — changing `case_b=100, case_c=200` shifts angles by at most **0.012°** across the entire grid. Instead, the root cause is **initialization**: `robustcov` starts IRLS from marginal `±2.5σ` clipping plus SVD, which lands around **45°** off under dense one-sided shifts, unlike R's MacroPCA warm start.
> In a paired 25-seed experiment (`initialization.csv`), feeding `DDC(OneStepWrapping)` **only** into `_initialize()` while running IRLS on the raw data cut the median initial angle from **44.90° to 5.16°**, dropped the final angle from **42.02° to 3.97°**, improved **24 out of 25** pairs, and raised convergence from **20/25 to 25/25**. On our extended grid at `γ = 6`, default `CellPCA` recovers cleanly once `p >= 50` (`4.28°` at `p = 50`, `4.25°` at `p = 1,000`).
>
> On the right, we isolated **two concrete bugs** in `RobPy 0.0.6` DDC:
> - **Bug A:** `CellwiseOneStepM` pairs a `Huber(2.5)` rho-function with a hardcoded consistency factor `δ = 0.845` instead of `0.9675`, inflating scale estimates by **1.91×** and pushing median error to **25.16°**. Switching to `OneStepWrapping()` — exposed as `get_adapter('ddc_wrap')` — drops the error to **4.51°** (`2.41°` vs. R DDC, Jaccard **0.972**).
> - **Bug B:** `_get_predicted_values()` hardcodes `|r| >= 0.5`, silently ignoring user `min_correlation < 0.5`. Patching that line plus wrapping cuts `γ = 4` error from **31.35° to 18.42°**."

### Slide 9 — 14-Regime Applicability & Failure Map (7:45 – 8:40)
> "This heatmap synthesizes everything into a **14-regime applicability and failure map** — 8 synthetic regimes on the left, 6 real-dataset regimes on the right — color-coded into PASS (`≤ 10°` vs. R), WARN (`10–20°`), FAIL (`> 20°` or silent NaN corruption), ERROR, and TIMEOUT.
>
> The practical recommendation for Python users is clear and complementary:
> - **For high-dimensional data (`p >= 200`, Glass, Golub):** use `CellPCA (robustcov 0.2.1)`, which is green across all `p = 200` and Glass clean regimes and 52× faster than R on Golub — though Golub's `10.8°` WARN warrants domain inspection.
> - **For low-dimensional dense shifts (`p <= 50`):** use `get_adapter('ddc_wrap')` or the R reference; avoid default `RobPy` DDC and raw `robustcov` initialization.
> - **For real data with NaNs or zero-variance columns:** always drop constant columns before DDC or R `cellPCA`, and rely on `cellpca-adapters` guards to block silent PCP failures and Spherical PCA hangs."

### Slide 10 — Limitations & Key Takeaways (8:40 – 9:20)
> "Finally, we want to be transparent about four limitations:
> 1. Our main synthetic benchmark uses one-sided uniform 20% shifts; two-sided or clustered outliers and automatic rank-`q` selection remain future work.
> 2. During cross-platform Linux verification (`review/RECHECK.md`), we caught 3/25 archival angle discrepancies from identical NumPy seeds caused by OS-level LAPACK factorizations inside `multivariate_normal`; we mitigated this via SHA-256 content-hashed caches and frozen control matrices.
> 3. Full Golub sits in our WARN band at **10.75°**, closer than R MacroPCA (`25.93°`), yet still deserving domain scrutiny.
> 4. Minimal reproducers for all 3 RobPy defects and the `robustcov` initialization finding are drafted and ready for upstream GitHub submission.
>
> To leave you with three takeaways: first, **independent validation changes engineering decisions**; second, **a complementary Python workflow works today** (`robustcov` for high `p`, `ddc_wrap` for low `p`); and third, **`cellpca-adapters` v0.1.0** gives practitioners a tested, guarded, pip-installable tool.
> Thank you — we're happy to take your questions."

---

## Part 4 — Technical Q&A Preparation (4–5 min, ALL Team Members Must Know Every Answer!)

### Q1. Why did `conformance.csv` pass `robustcov` at `p = 20, γ = 4` (`30.0°` vs R) while your Applicability Map marks it FAIL?
- **Answer:** Those are **two different criteria** serving two purposes:
  - In our mid-term Slide 9 tolerance test (`results/conformance.csv`), the threshold is data-driven: `max(1°, Q_0.95(R cellPCA vs. R MacroPCA))`. At `p = 20, γ = 4`, the two R references themselves disagree by up to **40.2°** (`Q_0.95`), so `30.0°` technically falls inside the inter-reference band (`PASS`, giving 7/8 for `CellPCA`).
  - However, for practical engineering guidance in the **14-regime Applicability Map**, a 30° subspace error is clearly unusable, so we enforce strict absolute thresholds (`≤ 10°` PASS, `10–20°` WARN, `> 20°` FAIL), marking `p = 20, γ = 4` as **FAIL**. We report both explicitly.

### Q2. In your `robustcov` initialization experiment (`initialization.csv`), how do you know the improvement came from the initial subspace rather than the fixed residual scales `σ̂_j`?
- **Answer:** Great catch — and we should be precise about that! In `robustcov 0.2.1`, `_initialize()` computes both the initial basis/location `(μ_0, V_0)` and the initial column scales `σ̂_j` from the imputed matrix before IRLS runs on raw `X`. Our paired experiment proves that replacing `_initialize()`'s input with `DDC(OneStepWrapping)` fixes 24/25 seeds (`42.02° → 3.97°`, convergence `20/25 → 25/25`), whereas changing IRLS row weights (`case_b, case_c`) changes angles by `≤ 0.012°`. Disentangling the initial subspace from the fixed `σ̂_j` inside `_initialize()` is a clean next ablation for the upstream `robustcov` PR.

### Q3. Why did the Linux re-run (`review/RECHECK.md`) differ on 3 out of 25 seeds at `p = 20, γ = 6` even with the same random seeds?
- **Answer:** `np.random.Generator.multivariate_normal` relies on SVD/Cholesky from the OS BLAS/LAPACK backend (MKL/OpenBLAS on Windows vs. OpenBLAS on Linux). At `p = 20, γ = 6`, `robustcov`'s IRLS objective is strongly bimodal (IQR `5.6°–52.7°`), so a `10^-15` sign/rounding difference in eigenvectors flips 3 seeds across the basin boundary! Notice that on **bit-identical exported matrices** (our frozen control matrix & all 400 R fits), Windows and Linux agree to `0.00°`. That's why our R bridge uses **SHA-256 content hashes of the actual matrix bytes** rather than trusting seed numbers alone.

### Q4. Why not use `rpy2` to call R directly inside Python?
- **Answer:** Two engineering reasons: (1) **Packaging & portability** — `rpy2` requires C/R shared-library linkage that breaks frequently on Windows and across R versions; (2) **Licensing hygiene** — `rpy2` is GPL-2, whereas our `cellpca-adapters` package is MIT-licensed. Calling `Rscript` as a black-box subprocess over temporary ASCII CSVs keeps the boundary clean, portable, timeout-safe, and legally MIT-compatible.

### Q5. Why did you NOT bundle `dfm/pcp` or the authors' `cellPCA_code.R` inside `Team4_Code.zip`?
- **Answer:** Licensing hygiene. Neither `dfm/pcp` nor the authors' `cellPCA_code.R` carries an explicit open-source license allowing redistribution. Instead, `cellpca-adapters` resolves `pcp` dynamically (optional install or `PCP_PATH`) and accepts an explicit `cellpca_r_path` for `cellPCA_code.R`, with a SHA-256 verification helper and download instructions in `README.md`.

### Q6. Why did you change `largest_principal_angle()` from `arccos(σ_min(Q_V^T Q_U))` to `scipy.linalg.subspace_angles()`?
- **Answer:** For nearly identical subspaces with angle `θ < 10^-8` rad, `cos(θ) = 1 - θ^2/2` rounds to `1.0` in IEEE-754 float64, so `arccos(σ_min)` loses half its digits or collapses to `0`. `scipy.linalg.subspace_angles` implements Björck & Golub's algorithm using the sine of small angles via the orthogonal residual `Q_U - Q_V (Q_V^T Q_U)`, achieving `< 10^-14` degree accuracy even on `10^-10` radian tilts (verified by `test_nearly_coincident_subspaces`).

### Q7. Why does `R MacroPCA` fail on clean data (`γ = 0`) if you keep its default `scale = TRUE`?
- **Answer:** Because our synthetic model `Σ = U Λ U^T + σ^2 I` has heterogeneous column variances (`diag(Σ)` is non-constant). Setting `scale = TRUE` divides each column by its robust scale, changing the target from **covariance PCA** (`Σ`) to **correlation PCA** (`D^{-1/2} Σ D^{-1/2}`), whose leading eigenvectors are genuinely rotated by **23.85°** (`p = 20`) and **22.72°** (`p = 200`). Setting `scale = FALSE` aligns the estimand and drops the clean error to **3.96° / 3.62°**.

### Q8. On full Golub (`72×7,129`), why is `robustcov` at `10.75°` (WARN) against R `cellPCA`? Is it broken?
- **Answer:** No — in fact, `robustcov` agrees with R `cellPCA` **much closer than R `MacroPCA` does** (`10.75°` vs. `25.93°`), achieves **0.899** cell-flag F1 (precision/recall balance on over 500,000 cells), and finishes **52× faster** (`3.02 s` vs. `157.89 s`). We label it **WARN** rather than PASS strictly because our applicability rule sets `10°` as the PASS cutoff, signaling that in ultra-high `p >> n` regimes practitioners should cross-check leading loadings.

### Q9. Why does `RobPy DDC` time out (`> 60 s`) on `Glass` (`p = 737`) and `Golub` (`p = 500, 7129`) while R `MacroPCA` finishes in `< 10 s`?
- **Answer:** R `cellWise::MacroPCA` automatically switches to `fastDDC` (C++ / RcppArmadillo) with vectorized pairwise correlation screening. `RobPy 0.0.6` implements DDC's pairwise correlation and neighbor-prediction loops in pure Python with `O(p^2)` Python overhead, hitting `> 60 s` already at `p = 500`.

### Q10. Have you already submitted the bug reports / PRs to `RobPy` and `robustcov`?
- **Answer:** Not yet submitted publicly — we have drafted minimal, self-contained reproducers for all 3 `RobPy` issues (`CellwiseOneStepM` `δ = 0.845` scale inflation, hardcoded `>= 0.5` correlation cutoff, and `Spherical PCA` NaN hang / 0-variance DDC crash) plus the `robustcov` `p = 20` initialization finding, ready to open on their upstream GitHub trackers right after the defense.

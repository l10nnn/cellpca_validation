# Как самостоятельно проверить и отревьюить progress report

Код, результаты и проверочные скрипты в этой папке писал Claude (ИИ-ассистент). Поэтому его же проверки
(`review/*.py`, `check_numbers.py`) — это **не независимая** валидация, а только удобный старт.
Настоящая проверка — части B–F, их делаете вы.

Все команды — для PowerShell, из папки `HDDA_Project\cellpca_validation`. Окружение уже есть в `HDDA_Project\.venv`,
поэтому в начале сессии один раз задайте:
```
$py = "..\.venv\Scripts\python.exe"
```
(На новом компьютере сначала: `py -3.13 -m venv ..\.venv` и `& $py -m pip install -r requirements.txt`.)

## A. Быстрая проверка (≈10 минут, без R)

1. Запустить автоматические проверки:
   ```
   & $py review\sanity_checks.py
   ```
   Ожидается `25/25 checks passed` и одна строка `EXPECTED-FAIL` про CellPCA (robustcov не установлен).
   Что проверяется:
   - метрика угла на известных ответах (0°, 90°, 17.19°) и инвариантность к повороту, знаку и масштабу;
   - генератор: собственные значения, доля сдвинутых ячеек ≈ 20%, детерминизм по seed;
   - каждый адаптер на чистых данных;
   - пересчёт трёх случайных углов из `results/angles_raw.csv` с нуля;
   - `summary.csv` равен медианам сырых данных;
   - все строки CellPCA помечены как «not re-run»;
   - по 25 прогонов на каждую точку.
2. Проверить, что числа на слайдах есть в таблицах:
   ```
   & $py slides\check_numbers.py
   ```
3. Открыть `slides/progress_team4.pptx` рядом с `results/summary.csv` и сверить глазами 3–4 числа на слайдах 6 и 8.

## B. Полное воспроизведение (≈30 минут; для R-части нужен R)

Идея: сохранить копию текущих результатов, посчитать всё заново и сравнить. Git в этой папке нет,
поэтому **сначала обязательно сделайте копию** — иначе оригиналы пропадут.

0. Резервная копия (один раз, до всего остального):
   ```
   Copy-Item results results_backup -Recurse
   Copy-Item results\summary.csv results\summary_reference.csv
   ```
1. Python-часть (DDC при p = 200 — самое долгое, ≈10 минут):
   ```
   Remove-Item results\angles_raw.csv
   & $py run_experiment.py --methods pca pcp robpca spca ddc --seeds 25
   ```
2. R-часть.
   - Нужно установить:
     - R 4.6.x;
     - в R: `install.packages(c("cellWise","RobStatTM","rrcov","robustHD"))`;
     - zip с кодом авторов, распакованный так, чтобы получился путь
       `vendor\r_cellpca_download\extracted\cellPCA_R_code_and_example_script\cellPCA_code.R`
       (здесь он уже лежит; ссылка на скачивание — в `VERSIONS.md`).
   - Если R стоит не в `C:\Program Files\R\R-4.6.2`, задайте путь (PowerShell): `$env:RSCRIPT = "...\Rscript.exe"`.
     Для своей библиотеки пакетов — `$env:RLIB = "..."`.
   ```
   Remove-Item results\angles_raw_r.csv
   & $py r_bridge\run_r.py --method macropca --seeds 25
   & $py r_bridge\run_r.py --method cellpca --seeds 25
   ```
3. Пересобрать таблицу и сравнить с сохранённой копией:
   ```
   & $py summarize.py
   & $py review\compare_summary.py
   ```
   - **На том же компьютере** ожидается 0 расхождений больше 0.05°. Скрипт сравнения проверен на совпадающих данных; полный перезапуск с нуля ещё никто не делал.
   - **На другом компьютере** небольшие расхождения нормальны: другая сборка numpy/LAPACK даёт другую реализацию
     выборки (так было с 26.0° → 27.02°, см. `VERSIONS.md`). Тогда запустите сравнение с порогом, например
     `& $py review\compare_summary.py results\summary_reference.csv 3`. Проверьте, что новые медианы попадают в IQR старых и что выводы слайдов не меняются:
     R cellPCA ≥ 3× лучше PCA при γ = 6, CellPCA-fallback при p = 20 близок к PCA.
4. Вернуть исходные результаты (если новые не нужны):
   ```
   Remove-Item results -Recurse
   Rename-Item results_backup results
   ```

## C. Код-ревью: порядок чтения и что искать

Файлы маленькие, всё читается за ≈1 час.

| Файл | Вопросы ревьюера |
|---|---|
| `metrics.py` | Правильно ли брать **минимальное** сингулярное число для **наибольшего** угла? Что, если V не ортонормирована? |
| `scenarios/paper_setting.py` | Совпадает ли с исходным `..\setting_check.py` (тот же порядок вызовов RNG)? Сдвиг всегда «+γσ_j» — так ли в статье? |
| `adapters/*.py` | Ориентация loadings: sklearn хранит k×p, RobPy — p×k; везде ли возвращается p×2? |
| `adapters/pcp_dfm.py` | Центрирование медианой и `maxiter=300` — откуда? Сходится ли PCP (см. D7)? |
| `adapters/ddc_robpca.py` | DDC с параметрами по умолчанию, затем ROBPCA на импутированных данных — разумный ли это «manual two-step»? |
| `run_experiment.py` | Ошибки не теряются молча (`status`)? Пропуск уже посчитанных строк не смешивает разные версии кода? |
| `r_bridge/fit_r.R`, `run_r.py` | R получает ровно те же X? (Проверка 6 в `sanity_checks.py`.) Параметры MacroPCA/cellPCA (см. D1, D3). |
| `summarize.py` | Медиана и квартили по `status == ok`; fallback-строки только для CellPCA. |
| `slides/build_slides.py` | Заголовки с выводами проверяются по данным (`gate_ok`)? Нет ли чисел, набитых вручную? |

## D. Ревью методических решений (здесь ошибка вероятнее всего)

| # | Решение | Почему спорно | Как проверить |
|---|---|---|---|
| D1 | MacroPCA с `scale = FALSE` (в cellWise по умолчанию `TRUE`) | Меняет оценку подпространства | В `r_bridge/fit_r.R` поставить `scale = TRUE`, прогнать `--gammas 6 --seeds 10` в отдельный файл и сравнить |
| D2 | DDC → ROBPCA с параметрами RobPy по умолчанию | Результат «не лучше PCA» противоречит нашему proposal | Попробовать `DDC(min_correlation=0.3)` или `DDC(chi2_quantile=0.95)`; сравнить флаги с R `cellWise::DDC` на тех же X |
| D3 | cellPCA авторов с параметрами по умолчанию | В статье могли быть другие настройки | Сверить с разделом симуляций arXiv:2408.13596 |
| D4 | Наш генератор — приближение | 3-е собственное значение 0.11, только положительные сдвиги, равномерно 20% ячеек | Сверить с описанием симуляций в статье |
| D5 | Эквивалентность рефакторинга по бутстрэп-ДИ, а не побитово | Разные LAPACK дают разные данные | Запустить `..\setting_check.py` (нужен robustcov) или сравнить первые строки X |
| D6 | Времена — wall clock при параллельных прогонах | 5.5 с / 40 с — грубые оценки | Замерить один прогон без параллели |
| D7 | Предупреждения подавлены (`warnings.filterwarnings("ignore")`) | PCP мог бы не сходиться за 300 итераций незаметно | Проверено 4 Nov: сошёлся во всех 200 прогонах (p × γ × 25 seeds). Перепроверить: включить `logging` и искать `convergence not reached` |
| D8 | Критерий «R воспроизводит статью» — только медианы при γ = 6 | При γ = 4, p = 20 разброс у R огромный (IQR 6.7–30.0°) | Посмотреть квартили в `summary.csv` и решить, нужен ли критерий строже |

## E. Проверка утверждений на слайдах

| Утверждение | Где доказательство |
|---|---|
| R cellPCA в 10.8× / 6.7× лучше PCA при γ = 6 | `results/summary.csv`, строки γ = 6 |
| TopGear-пример воспроизведён | `results/topgear_check_output.txt` против виньетки cellWise `MacroPCA_examples` |
| CellPCA ≈ PCA при p = 20 (**гипотеза**, не перезапущено) | `results/fallback_table.csv` — числа из старого прогона |
| robustcov не устанавливается с PyPI | `VERSIONS.md`; повторить `pip index versions robustcov` |
| DDC → ROBPCA не лучше PCA до γ = 4 | `summary.csv`; см. D2 |
| 1.2% чистых строк при p = 20 | 0.8²⁰ = 0.0115 — посчитать вручную |

## F. Ручные проверки (нельзя автоматизировать)

- [ ] Открыть https://www.openml.org/d/45090. Это действительно Golub, 72 × 7129?
- [ ] Открыть https://wis.kuleuven.be/statdatascience/robust/software. Ссылка на zip cellPCA та же?
- [ ] Статус robustcov: страница PyPI, репозиторий smiryusupov/robustcov, связаться с автором.
- [ ] Прочитать раздел симуляций статьи arXiv:2408.13596 и сверить с D3 и D4.
- [ ] Прогнать доклад вслух с таймером (`slides/script_3_speakers.md`).

## G. Как ревьюить дальше через GitHub

Это относится к репозиторию `robust-pca-validation`, а не к этой папке. Чтобы каждое изменение смотрел
второй человек, работайте там через ветки и pull request:

1. GitHub Desktop → **Current branch → New branch** (например, `fix-ddc-adapter`).
2. Внести изменения → **Commit** → **Publish branch**.
3. **Create Pull Request** (откроется сайт GitHub) → описать, что и зачем изменено.
4. Ревьюер на вкладке **Files changed** оставляет комментарии к строкам, затем **Review changes → Approve** или **Request changes**.
5. После одобрения — **Merge pull request**, а в GitHub Desktop переключиться на `main` и нажать **Fetch / Pull**.

Чтобы `main` нельзя было менять без ревью: репозиторий → Settings → Branches → Add rule → `main` →
«Require a pull request before merging».

## Кто что проверяет (предложение)

| Кто | Части |
|---|---|
| Лев | A, B (воспроизведение, включая R) |
| Дина | D, E, F (методика, утверждения, ссылки) |
| Семён | C, G (код-ревью, настройка PR и защиты `main`) |

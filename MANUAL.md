# Genetic Advance Analyzer — User Manual (v1.5.5)

**Author:** Dr. Abdelhalim Khaled — Plant Ecophysiology, University of Concepción


## 1. What the app does

Genetic Advance Analyzer (GAA) regresses crop traits on their release or evaluation year, reports the realized annual genetic gain (slope, SE, 95 % CI), and computes the standard phenotypic genetic advance GA = k × h² × SDp. A valid heritability h² is required before any run — GA is biologically meaningless without it.

## 2. Loading data

- **Load Excel / CSV…** — choose a file. The first sheet (Excel) or the whole file (CSV) is read.
- The app expects a YEARS column (or a column you designate as years) and one or more numeric trait columns.
- Missing values in years or traits are dropped for that row.

## 3. Choosing the analysis mode

- **Yearly means** (default, recommended for replicated experiments): one mean per year. SD/SE error bars appear only when every year has ≥ 2 observations.
- **Individual values** (exploratory): every observation is used. Assumes independence; replicates within a year produce pseudoreplication and optimistic p-values. A warning is shown before the run.
- **Mixed model** (requires `pip install statsmodels`): select a block/replicate/location column under “Random effect (block/rep)”. The app fits `trait ~ year + (1|block)` by REML. This is the correct inference for replicated multi-environment data. Error bars are disabled; non-convergence is reported in the notes.

## 4. Heritability (h²)

- Global h² starts blank and must be filled (0–1) before Run.
- Double-click any h² cell in the results table to set a trait-specific value; GA and GA % update immediately.

## 5. Selection intensity k

Default k = 1.76 (≈ 10 % selected). Change it in the controls; GA is recomputed on the next run (or immediately for the current table if only k changed and results are still valid).

## 6. Bonferroni correction

Tick the box to divide the α thresholds by the number of selected traits; significance stars then use the stricter thresholds.

## 7. Running and interpreting results

Click **Run analysis**. For each trait you obtain:

- slope b (realized annual gain), intercept a, slope SE, 95 % CI, R², p-value
- realized gain as percentage of the mean
- GA = k × h² × SDp and GA % of the mean

## 8. Stale-analysis guard

If you change the Y mode, k, global h², selected traits, or the YEARS column after a run, a red warning appears: the exported numbers no longer match the controls. Re-run the analysis; exports also ask for confirmation while stale.

## 9. Residual diagnostics and linearity

Use **Residual diagnostics & linearity check…** to inspect:

- Residuals vs fitted and residuals vs year
- Normality warning (Jarque-Bera style)
- Outlier flags (|studentized residual| > 3)
- Curvature check (linear vs quadratic F-test)

## 10. Replicated designs

Prefer the mixed-model mode when a block/replicate column is available. Without statsmodels, use Yearly means for inference and treat Individual values as exploratory only.

## 11. Exporting

- **Export Results…**: table with friendly column names (Excel or CSV).
- **Save Data + Stats as Excel…**: summary + per-trait sheets + Analysis_settings sheet.
- **Save Figure as Image…**: PNG/JPG/PDF/TIFF at chosen DPI.

## Citation

Elazab A (2026). Genetic Advance Analyzer (v1.5.5). https://github.com/elazabemah-commits/GeneticAdvanceAnalyzer

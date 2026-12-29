# Genetic Advance Analyzer — User Manual (v1.5.5)

**Author:** Dr. Abdelhalim Khaled — Plant Ecophysiology, University of Concepción

## Citation

Elazab A (2026). Genetic Advance Analyzer (v1.5.5). https://github.com/elazabemah-commits/GeneticAdvanceAnalyzer

## 1. What the app does

Genetic Advance Analyzer (GAA) regresses a crop trait on its release/evaluation
year, reports the realized genetic gain over time (the slope of years vs.
trait), and computes the standard phenotypic genetic-advance formula
`GA = k × h² × SDp` with `GA % = 100 × GA / Mean`.

## 2. Quick start

1. **Load data**: `Load CSV / Excel…`, or `Paste Table…`, or add columns
   manually. The first column is usually the Years column.
2. **Select** exactly ONE column in *YEARS ONLY* and one or more traits in
   *TRAITS* (Ctrl+A selects all traits).
3. Enter **h²** (0–1). The entry starts **blank on purpose**: GA is
   biologically meaningless without an appropriate heritability. For a
   preliminary run with unknown h² you may enter 0, but GA/GA % will be 0 —
   realized gain (slope) is still valid.
4. Choose the **selection intensity k** (5 %, 10 %, or 20 % selection).
5. Click **RUN REGRESSION + GENETIC ADVANCE ANALYSIS**.
6. Switch to **TAB 2** to style and export figures, or use
   **Export Results…** / **Save Data + Stats as Excel…**.

## 3. Yearly means vs. Individual values

- **Yearly means** (default, recommended): one mean per year is regressed.
  This is the correct mode for replicated experiments. SD or SE error bars
  are available only when every year has at least 2 observations (a single
  observation has no defined SD/SE).
- **Individual values**: all rows are used as if independent. If your experiment
  has replicates/blocks inside years, this causes **pseudoreplication**:
  p-values, R² and stars are optimistic. GAA warns you *before* running and
  labels the output EXPLORATORY. Use this mode only to explore raw data.

## 4. Reading the results table

| Column | Meaning |
|---|---|
| Slope b | Realized annual gain in trait units per year |
| Slope SE / 95 % CI | Precision of the slope; CI excludes 0 ⇒ significant trend |
| R², p-value, Sig. | Fit quality and two-sided slope test (* p≤0.05, ** p≤0.01, *** p≤0.001) |
| Trend | ↑ gain / ↓ decline |
| Mean, SDp | Overall mean and phenotypic standard deviation |
| Annual Gain, Annual Gain % | Slope b and 100×b/Mean (valid regardless of h²) |
| GA, GA % | k×h²×SDp and 100×GA/Mean — depend on h² |

**Per-trait h²**: double-click a cell in the *h²* column and enter a
trait-specific heritability; GA and GA % are recomputed immediately.

## 5. Heritability (h²) requirements

GA scales linearly with h². Use a heritability estimate that matches your
trait, population and environment (e.g., from the same experiment via
variance components). A blanket h² = 0.5 is not a scientifically sound default,
which is why the field starts empty.

## 6. SDp limitations

`SDp` is the phenotypic standard deviation of all observations pooled across
years. If genotypes differ strongly in variance, or years differ in scale,
pooled SDp may not represent the selection candidate pool; interpret GA %
as an approximation.

## 7. Slope SE, CI and multiple traits

- The 95 % CI on the slope is the primary uncertainty statement for realized
  gain. If it includes 0, the trend is not significant.
- With several traits, chance capitalization inflates false positives. Tick
  **Bonferroni correction** to divide the α thresholds by the number of
  selected traits; stars then use the stricter thresholds.

## 8. Stale-analysis guard

If you change the Y mode, k, global h², selected traits, or the YEARS column
after a run, a red warning appears: the exported numbers no longer match the
controls. Re-run the analysis; exports also ask for confirmation while stale.

## 9. Residual diagnostics and linearity

Use **Residual diagnostics & linearity check…** to inspect:

- **Residuals vs fitted** and **residuals vs year** — look for patterns
  (curvature, funnel shapes).
- **Normality warning** (Jarque-Bera style skewness/kurtosis test of the
  residuals). Small p suggests departures from normality. The test is
  unreliable below ~8 year levels — treat it as a screening flag.
- **Outlier flags** — years with |studentized residual| > 3 (each residual scaled by its own standard error, so a single extreme year cannot mask itself).
- **Curvature check** — F-test of the linear fit against a quadratic fit.
  A small p warns that a linear year trend may be inadequate; consider a
  quadratic or other nonlinear model.

## 10. Replicated designs (blocks, replicates, locations)

The proper analysis of replicated multi-environment data is a **mixed model**
with year fixed and block/replicate/location random. GAA v1.5.5 fits exactly
that model when statsmodels is installed:

1. `pip install statsmodels`
2. Choose the block/replicate column in **Random effect (block/rep)**.
3. Run — the slope, its SE, p-value and 95 % CI come from
   `trait ~ year + (1|block)` fit by REML; figures show yearly means with the
   mixed-model trend; non-convergence is flagged in the notes.

Without statsmodels, fall back to **Yearly means** for inference and treat
**Individual values** as exploratory only.

## 11. Exporting

- **Export Results…**: one table with friendly column names (Excel or CSV).
- **Save Data + Stats as Excel…**: summary + per-trait sheets (year, mean,
  SD/SE, fitted values) + an **Analysis_settings** sheet recording source file,
  years column, mode, k, h² values, Bonferroni status, date/time and version.
- **Save Figure as Image…**: PNG/JPG/PDF/TIFF at the chosen DPI; current
  figure controls are applied automatically before saving.

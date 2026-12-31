# Genetic Advance Analyzer v1.5.5

**Author:** Dr. Abdelhalim Khaled — Plant Ecophysiology, University of Concepción

## Citation

Elazab, A. (2026). Genetic Advance Analyzer (Version 1.5.5) [Computer software]. GitHub. https://github.com/elazabemah-commits/GeneticAdvanceAnalyzer

Genetic Advance Analyzer quantifies genetic progress over time: it regresses crop traits on their
release/evaluation year, reports realized annual gain (slope, SE, 95% CI), and computes the standard
phenotypic genetic advance GA = k × h² × SDp. Yearly-means mode is the default for replicated
experiments; Individual-values mode is exploratory; a random-intercept mixed model is available for
replicated designs. A valid h² is required before running — GA is biologically meaningless without it.

Desktop application for regressing crop traits on release/evaluation year and reporting realized gain plus standard phenotypic genetic advance.

## Run

```bash
pip install -r requirements.txt
python genetic_advance_analyzer.py
```

## Statistical outputs

For each selected trait, the app reports:

- OLS slope `b` and intercept `a`
- slope standard error and 95% confidence interval
- R² and two-sided slope p-value
- realized annual gain `b` and `100 × b / Mean`
- standard genetic advance `GA = k × h² × SDp` and `GA % = 100 × GA / Mean`

## v1.5.5 — second-audit safety upgrades

- **h² is required and starts blank.** GA is biologically meaningless without an appropriate heritability; a run is refused until a valid (0–1) h² is entered.
- **Per-trait heritability.** Double-click the h² cell in the results table to set a trait-specific h²; GA and GA % are recomputed immediately.
- **Individual-values mode is exploratory.** A warning is shown *before* running, and the mode label marks all inference as exploratory (pseudoreplication risk with replicates/blocks within years).
- **Stale-settings guard.** Changing the Y mode, selection intensity k, global h², selected traits or the YEARS column after a run flags “re-run before exporting”; export warns and lets you abort.
- **Failed runs clear results.** Invalid years, invalid h², missing selections or nothing computable wipes the previous table.
- **Friendlier exports.** Readable column names (`Slope SE`, `95% CI lower`, …) plus an `Analysis_settings` sheet (source, years column, mode, k, h² values, Bonferroni, date/time, version) in the Excel export.
- **Validated figure controls** (width/height/DPI/font/point > 0, decimals ≥ 1) with clear errors, and saving a figure applies current controls first.
- **Residual diagnostics window**: residuals vs fitted and vs year, Jarque-Bera-style normality warning, outlier flags (|studentized residual| > 3), and a linear-vs-quadratic F test that warns when a linear year trend may be inadequate.

## Modes

- **Yearly means**: one mean per year; SD/SE error bars are available only when every year has at least two observations.
- **Individual values**: all observations are used directly. Assumes independence; replicated observations within years can produce pseudoreplication and optimistic p-values. Use for exploration only.
- **Mixed model** (needs `pip install statsmodels`): pick a block/replicate column in "Random effect (block/rep)" and the app fits `trait ~ year + (1|block)` by REML — the correct inference for replicated designs. Error bars are disabled in this mode; non-convergence is reported.

## Testing

```bash
python -m unittest test_statistics -v
```

The tests cover incomplete-beta accuracy, known t/F critical values, regression statistics, two-point behavior, singleton SD/SE handling, Bonferroni stars, formatting, genetic-advance formulas, h² validation, staleness detection, figure-control validation, friendly export names, curvature detection, and residual diagnostics.

## Roadmap

Mixed-model inference (year fixed; block/replicate/location random) is **implemented** in
v1.5.5 (see "Mixed model" above). Possible future extensions: random slopes, multiple random
factors, and BLUP-based residual diagnostics for mixed fits.

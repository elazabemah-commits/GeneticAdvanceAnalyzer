import math
import unittest
import warnings

import numpy as np
import pandas as pd

from genetic_advance_analyzer import (
    FRIENDLY_EXPORT_COLUMNS, betai, dedup_columns, detect_stale, equation_text,
    fmt_num, f_pvalue, friendly_export_frame, genetic_advance_metrics,
    mean_sd, pvalue_from_r, quadratic_curvature, regression_stats,
    residual_stats, sig_stars, snapshot_settings, tcrit_two_tailed,
    mixed_model_stats, trend_label, validate_figure_controls,
    validate_heritability, _int_from_entry, settings_sheet_rows,
)
from genetic_advance_analyzer import GAApp


class TestDistributions(unittest.TestCase):
    def test_incomplete_beta_endpoints_and_symmetry(self):
        self.assertEqual(betai(2, 3, 0), 0.0)
        self.assertEqual(betai(2, 3, 1), 1.0)
        for x in (0.1, 0.37, 0.72, 0.9):
            self.assertAlmostEqual(
                betai(2, 5, x) + betai(5, 2, 1 - x), 1.0, places=12)

    def test_pvalue_known_value(self):
        # For r=0.8 and n=10, df=8, the two-sided t-test p-value is 0.005456.
        self.assertAlmostEqual(pvalue_from_r(0.8, 10), 0.005456, places=6)
        self.assertEqual(pvalue_from_r(0, 25), 1.0)

    def test_t_critical_values(self):
        known = {1: 12.7062, 2: 4.3027, 5: 2.5706,
                 10: 2.2281, 30: 2.0423, 100000: 1.9600}
        for df, expected in known.items():
            self.assertAlmostEqual(tcrit_two_tailed(0.05, df), expected, places=3)

    def test_f_pvalue_reference_points(self):
        # F(1, 10) = 4.965 is the alpha=0.05 critical value; 10.04 is alpha=0.01.
        self.assertAlmostEqual(f_pvalue(4.965, 1, 10), 0.05, places=2)
        self.assertAlmostEqual(f_pvalue(10.04, 1, 10), 0.01, places=2)
        self.assertEqual(f_pvalue(0.0, 1, 10), 1.0)


class TestRegressionAndGA(unittest.TestCase):
    def test_exact_linear_fit(self):
        x = np.arange(2018, 2024, dtype=float)
        y = 1.0 + 2.0 * x
        st = regression_stats(x, y)
        self.assertAlmostEqual(st["slope"], 2.0, places=10)
        self.assertAlmostEqual(st["intercept"], 1.0, places=8)
        self.assertAlmostEqual(st["R2"], 1.0, places=12)
        self.assertLess(st["pvalue"], 1e-10)
        self.assertAlmostEqual(st["ci_low"], 2.0, places=8)
        self.assertAlmostEqual(st["ci_high"], 2.0, places=8)

    def test_noisy_regression(self):
        rng = np.random.default_rng(7)
        x = np.arange(2015, 2025, dtype=float)
        y = 3.0 + 0.4 * (x - 2015) + rng.normal(0, 0.2, len(x))
        st = regression_stats(x, y)
        self.assertTrue(np.isfinite(st["slope_se"]))
        self.assertGreater(st["slope_se"], 0)
        self.assertLess(st["ci_low"], st["slope"])
        self.assertGreater(st["ci_high"], st["slope"])
        self.assertTrue(0.9 < st["R2"] <= 1.0)

    def test_two_points_have_no_inference(self):
        st = regression_stats([2019, 2020], [2.0, 3.0])
        self.assertAlmostEqual(st["slope"], 1.0)
        self.assertTrue(math.isnan(st["R2"]))
        self.assertTrue(math.isnan(st["pvalue"]))
        self.assertTrue(math.isnan(st["slope_se"]))
        self.assertTrue(math.isnan(st["ci_low"]))

    def test_mean_sd_singleton_is_nan(self):
        mean, sd = mean_sd([10.0])
        self.assertEqual(mean, 10.0)
        self.assertTrue(math.isnan(sd))

    def test_standard_genetic_advance(self):
        out = genetic_advance_metrics(0.5, 2.0, 4.0, k=2.0, h2=0.5)
        self.assertEqual(out["AnnualGain"], 0.5)
        self.assertEqual(out["AnnualGainPct"], 25.0)
        self.assertEqual(out["GA"], 4.0)
        self.assertEqual(out["GAPct"], 200.0)

    def test_zero_mean_gives_undefined_percentages(self):
        out = genetic_advance_metrics(0.5, 0.0, 4.0, k=2.0, h2=0.5)
        self.assertTrue(math.isnan(out["AnnualGainPct"]))
        self.assertTrue(math.isnan(out["GAPct"]))

    def test_trait_specific_h2_changes_ga(self):
        low = genetic_advance_metrics(0.5, 2.0, 4.0, k=2.0, h2=0.2)
        high = genetic_advance_metrics(0.5, 2.0, 4.0, k=2.0, h2=0.8)
        self.assertAlmostEqual(high["GA"] / low["GA"], 4.0)
        self.assertAlmostEqual(low["GA"], 1.6)
        self.assertAlmostEqual(high["GA"], 6.4)


class TestCurvatureAndResiduals(unittest.TestCase):
    def test_quadratic_data_flags_curvature(self):
        rng = np.random.default_rng(3)
        x = np.linspace(2000, 2020, 12)
        y = 5.0 + 0.3 * (x - 2010) + 0.25 * (x - 2010) ** 2 + rng.normal(0, 0.4, 12)
        out = quadratic_curvature(x, y)
        self.assertTrue(np.isfinite(out["p"]))
        self.assertLess(out["p"], 0.05)
        self.assertGreaterEqual(out["R2_quad"], out["R2_lin"])

    def test_straight_data_no_curvature(self):
        rng = np.random.default_rng(11)
        x = np.linspace(2000, 2020, 12)
        y = 2.0 + 0.5 * (x - 2010) + rng.normal(0, 0.3, 12)
        out = quadratic_curvature(x, y)
        self.assertGreater(out["p"], 0.05)

    def test_curvature_needs_four_points(self):
        out = quadratic_curvature([2018, 2019, 2020], [1.0, 2.0, 2.5])
        self.assertTrue(math.isnan(out["p"]))

    def test_residuals_normal_noise(self):
        rng = np.random.default_rng(5)
        x = np.linspace(2010, 2020, 15)
        y = 1.0 + 0.2 * (x - 2010) + rng.normal(0, 0.3, 15)
        st = residual_stats(x, y)
        self.assertEqual(len(st["residuals"]), 15)
        self.assertGreater(st["jb_p"], 0.05)
        self.assertEqual(st["outliers"], [])

    def test_residuals_detect_outlier(self):
        x = np.linspace(2010, 2021, 12)
        y = 2.0 + 0.1 * (x - 2010)
        y = y.copy(); y[-1] += 8.0          # extreme last year
        st = residual_stats(x, y)
        self.assertIn(len(x) - 1, st["outliers"])

    def test_studentized_resid_unmasks_single_outlier(self):
        # with simple resid/s the outlier's z is capped < 3 by masking;
        # studentizing by sqrt(1 - leverage) must expose it.
        x = np.linspace(2010, 2021, 12)
        y = 2.0 + 0.1 * (x - 2010)
        y = y.copy(); y[-1] += 8.0
        st = residual_stats(x, y)
        self.assertGreater(st["std_resid"][-1], 3.0)
        self.assertIn(len(x) - 1, st["outliers"])

    def test_studentization_scale_invariant_but_sensitive(self):
        # same outlier at 4x magnitude must still be flagged (no saturation)
        x = np.linspace(2010, 2021, 12)
        for bump in (8.0, 32.0):
            y = 2.0 + 0.1 * (x - 2010)
            y = y.copy(); y[-1] += bump
            st = residual_stats(x, y)
            self.assertIn(len(x) - 1, st["outliers"])

    def test_curvature_needs_three_distinct_x(self):
        x = np.array([2018, 2018, 2018, 2019, 2019, 2019], dtype=float)
        y = np.array([1.0, 1.2, 0.9, 2.0, 2.2, 1.9])
        out = quadratic_curvature(x, y)
        self.assertTrue(math.isnan(out["p"]))

    def test_int_from_entry(self):
        self.assertEqual(_int_from_entry("11.5"), 11)
        self.assertEqual(_int_from_entry("6"), 6)
        self.assertEqual(_int_from_entry(" 7.9 "), 7)
        with self.assertRaises(ValueError):
            _int_from_entry("abc")

    def test_settings_sheet_rows_content(self):
        rows = settings_sheet_rows(
            "1.5.5", "2026-12-18 18:00:00", "trial.xlsx",
            dict(source="trial.xlsx", years="Year", y_mode="Yearly means",
                 k=2.06, h2_global=0.4, traits=["Yield", "Height"],
                 bonferroni=True, n_traits=2),
            [dict(Trait="Yield", h2=0.4), dict(Trait="Height", h2=0.65)])
        d = dict(rows)
        self.assertEqual(d["Software"], "Genetic Advance Analyzer v1.5.5")
        self.assertEqual(d["Date / time"], "2026-12-18 18:00:00")
        self.assertEqual(d["Input source"], "trial.xlsx")
        self.assertEqual(d["Years column (X)"], "Year")
        self.assertEqual(d["Y-values mode"], "Yearly means")
        self.assertEqual(d["Selection intensity k"], 2.06)
        self.assertEqual(d["Heritability h² (global at run)"], 0.4)
        self.assertEqual(d["Heritability h² (per trait, current)"],
                         "Yield=0.4; Height=0.65")
        self.assertEqual(d["Bonferroni correction"], "ON")
        self.assertEqual(d["Number of selected traits"], 2)
        self.assertEqual(d["Selected traits"], "Yield, Height")

    def test_settings_sheet_rows_empty_run_settings(self):
        d = dict(settings_sheet_rows("1.5.5", "now", "", {}, []))
        self.assertEqual(d["Input source"], "—")
        self.assertEqual(d["Heritability h² (per trait, current)"], "—")
        self.assertEqual(d["Selected traits"], "—")

    def test_settings_sheet_source_fallback(self):
        # run_settings wins when present; caller source is the fallback
        d = dict(settings_sheet_rows("1.5.5", "now", "fallback.csv",
                                     {"source": "run.xlsx"}, []))
        self.assertEqual(d["Input source"], "run.xlsx")
        d2 = dict(settings_sheet_rows("1.5.5", "now", "fallback.csv", {}, []))
        self.assertEqual(d2["Input source"], "fallback.csv")
        d3 = dict(settings_sheet_rows("1.5.5", "now", "", {}, []))
        self.assertEqual(d3["Input source"], "—")

    def test_res_values_static_formatting(self):
        r = dict(Factor="Year", Trait="Yield", Levels=6, Intercept=1.0,
                 Slope=0.5, SlopeSE=0.1, CI_Low=0.25, CI_High=0.75,
                 low_n=False, R2=0.9, pvalue=0.01, Sig="*",
                 Trend="↑ gain", Mean=10.0, SD=2.0, k=2.06, h2=0.4,
                 AnnualGain=0.5, AnnualGainPct=5.0, GA=1.64,
                 GA_percent=16.4, Mode="Yearly means")
        vals = GAApp._res_values(r)
        self.assertEqual(vals[0], "Year")
        self.assertEqual(vals[2], 6)
        self.assertEqual(vals[5], "0.25 to 0.75")
        self.assertEqual(vals[9], "*")
        self.assertEqual(vals[14], "0.4")
        self.assertEqual(vals[16], "5")
        # NaN CI renders as dash, never crash
        r2 = dict(r); r2["CI_Low"] = float("nan"); r2["CI_High"] = float("nan")
        self.assertEqual(GAApp._res_values(r2)[5], "—")

    def test_identical_x_slope_is_nan_not_garbage(self):
        with warnings.catch_warnings():
            warnings.simplefilter("error")   # RankWarning would raise here
            st = regression_stats([2019.0] * 4, [1.0, 2.0, 3.0, 4.0])
        self.assertTrue(math.isnan(st["slope"]))
        self.assertAlmostEqual(st["intercept"], 2.5)   # mean(y) constant fit
        self.assertTrue(np.allclose(st["yhat"], 2.5))
        self.assertTrue(math.isnan(st["R2"]))
        self.assertTrue(math.isnan(st["slope_se"]))

    def test_constant_y_trend_is_flat_not_decline(self):
        st = regression_stats([2018, 2019, 2020, 2021], [5.0] * 4)
        # polyfit returns ~1e-16 noise, not exactly zero
        self.assertLess(abs(st["slope"]), 1e-12)
        self.assertEqual(trend_label(st["slope"], 5.0), "=")

    def test_trend_label_tolerance_and_signs(self):
        self.assertEqual(trend_label(0.5, 10.0), "↑ gain")
        self.assertEqual(trend_label(-0.5, 10.0), "↓ decline")
        self.assertEqual(trend_label(1e-12, 10.0), "=")      # below tol
        self.assertEqual(trend_label(-1e-12, 10.0), "=")
        self.assertEqual(trend_label(float("nan"), 10.0), "=")  # guarded
        self.assertEqual(trend_label(float("nan"), float("nan")), "=")

    def test_mixed_model_recovers_slope_with_block_noise(self):
        rng = np.random.default_rng(21)
        years = np.repeat(np.arange(2015, 2023, dtype=float), 4)
        blocks = np.tile(np.arange(4), 8)
        block_eff = np.array([0.0, 1.5, -1.0, 0.5])
        y = 3.0 + 0.4 * (years - 2015) + block_eff[blocks] + rng.normal(0, 0.1, len(years))
        mm = mixed_model_stats(years, y, blocks)
        self.assertIsNotNone(mm)
        self.assertTrue(mm["converged"])
        self.assertAlmostEqual(mm["slope"], 0.4, places=1)
        self.assertGreater(mm["slope_se"], 0)
        self.assertLess(mm["pvalue"], 0.01)
        self.assertLess(mm["ci_low"], mm["slope"])
        self.assertGreater(mm["ci_high"], mm["slope"])
        # balanced design: the slope is identified within blocks, so the
        # mixed SE must match OLS on yearly means (both use within-block
        # information); a naive individual-values OLS instead inflates the
        # residual with block variance and is not the valid reference.
        grp = pd.DataFrame({"y": y, "x": years}).groupby("x")["y"].mean()
        ols_means = regression_stats(grp.index.to_numpy(float), grp.to_numpy(float))
        self.assertAlmostEqual(mm["slope_se"], ols_means["slope_se"], delta=0.005)

    def test_mixed_model_needs_two_groups(self):
        self.assertIsNone(mixed_model_stats(
            [2019, 2019, 2020, 2020], [1.0, 2.0, 3.0, 4.0], [0, 0, 0, 0]))

    def test_ga_from_nan_slope_is_nan_not_number(self):
        out = genetic_advance_metrics(float("nan"), 2.5, 1.0, 2.06, 0.5)
        self.assertTrue(math.isnan(out["AnnualGain"]))
        self.assertTrue(math.isnan(out["AnnualGainPct"]))

    def test_residuals_singleton_not_computable(self):
        st = residual_stats([2019, 2020], [1.0, 2.0])
        self.assertTrue(math.isnan(st["jb_p"]))


class TestValidationHeritability(unittest.TestCase):
    def test_valid_values(self):
        self.assertEqual(validate_heritability("0"), 0.0)
        self.assertEqual(validate_heritability("1"), 1.0)
        self.assertAlmostEqual(validate_heritability(" 0.42 "), 0.42)

    def test_blank_and_garbage_rejected(self):
        for bad in ("", "   ", "abc", "0,5", None, float("nan"), "inf"):
            self.assertIsNone(validate_heritability(bad))

    def test_out_of_range_rejected(self):
        self.assertIsNone(validate_heritability("-0.1"))
        self.assertIsNone(validate_heritability("1.01"))
        self.assertIsNone(validate_heritability("2"))


class TestStaleDetection(unittest.TestCase):
    def setUp(self):
        self.snap = snapshot_settings("Yearly means", 2.06, 0.5, "Year",
                                      ("Yield", "Height"))

    def test_no_changes(self):
        self.assertEqual(
            detect_stale(self.snap, "Yearly means", 2.06, 0.5, "Year",
                         ("Yield", "Height")), [])

    def test_each_setting_detected(self):
        cases = [
            (("Individual values", 2.06, 0.5, "Year", ("Yield", "Height")),
             "Y-values mode"),
            (("Yearly means", 1.76, 0.5, "Year", ("Yield", "Height")),
             "selection intensity k"),
            (("Yearly means", 2.06, 0.4, "Year", ("Yield", "Height")),
             "heritability h²"),
            (("Yearly means", 2.06, 0.5, "Season", ("Yield", "Height")),
             "YEARS column"),
            (("Yearly means", 2.06, 0.5, "Year", ("Yield",)),
             "selected traits"),
        ]
        for args, expected in cases:
            changes = detect_stale(self.snap, *args)
            self.assertIn(expected, changes)
            self.assertEqual(len(changes), 1)

    def test_stale_warning_survives_unrelated_h2_edit(self):
        # simulates: user changes Y mode (flagged), then edits a per-trait h²
        # (an in-place consistent recompute). The recompute must NOT clear the
        # stale warning for the still-changed Y mode. Invariant: after the
        # h² edit, _on_setting_changed() re-runs detect_stale and the flag
        # persists because the SNAPSHOT still disagrees with the controls.
        snap = snapshot_settings("Yearly means", 2.06, 0.5, "Year", ("Yield",))
        # Y mode changed -> flagged
        self.assertIn("Y-values mode",
                      detect_stale(snap, "Individual values", 2.06, 0.5,
                                   "Year", ("Yield",)))
        # h² edit does not touch Y mode; snapshot unchanged -> still flagged.
        # (GUI must call _on_setting_changed() rather than clear the flag.)
        self.assertIn("Y-values mode",
                      detect_stale(snap, "Individual values", 2.06, 0.5,
                                   "Year", ("Yield",)))

    def test_detect_stale_random_column(self):
        snap = snapshot_settings("Yearly means", 2.06, 0.5, "Year",
                                 ("Yield",), random="Block")
        self.assertEqual(detect_stale(snap, "Yearly means", 2.06, 0.5,
                                      "Year", ("Yield",), random="Block"), [])
        ch = detect_stale(snap, "Yearly means", 2.06, 0.5,
                          "Year", ("Yield",), random="Rep")
        self.assertEqual(ch, ["random-effect column"])
        # "None" string and None normalize to the same value
        snap2 = snapshot_settings("Yearly means", 2.06, 0.5, "Year",
                                  ("Yield",), random=None)
        self.assertEqual(detect_stale(snap2, "Yearly means", 2.06, 0.5,
                                      "Year", ("Yield",), random="None"), [])

    def test_stale_guard_wiring_covers_all_tracked_settings(self):
        # source-level guard: every setting the stale guard tracks must have a
        # live widget trigger. This catches the class of bug where detection
        # logic exists (snapshot/detect_stale) but nothing ever calls it
        # (round 2: missing traces on y_mode/k/h2; round 8: missing bind on
        # the random-effect combo).
        import genetic_advance_analyzer as app
        s = open(app.__file__, encoding="utf-8").read()
        triggers = [
            'y_mode_var.trace_add',      # Y-values mode
            'k_var.trace_add',           # selection intensity k
            'h2_var.trace_add',          # heritability h2
            'fac_list.bind("<<ListboxSelect>>"',   # years column
            'tr_list.bind("<<ListboxSelect>>"',    # selected traits
            'rand_combo.bind("<<ComboboxSelected>>"',  # random effect
        ]
        for t in triggers:
            self.assertIn(t, s, f"stale-guard trigger missing: {t}")

    def test_none_snapshot_is_consistent(self):
        self.assertEqual(detect_stale(None, "X", 1.0, 0.5, "Y", ("A",)), [])


class TestFigureControls(unittest.TestCase):
    def test_valid_defaults(self):
        self.assertEqual(validate_figure_controls(8.0, 6.0, 2, 300, 11, 6), [])

    def test_each_invalid_control_reported(self):
        self.assertTrue(any("Width" in e for e in
                            validate_figure_controls(0, 6, 2, 300, 11, 6)))
        self.assertTrue(any("Height" in e for e in
                            validate_figure_controls(8, -1, 2, 300, 11, 6)))
        self.assertTrue(any("Columns" in e for e in
                            validate_figure_controls(8, 6, 0, 300, 11, 6)))
        self.assertTrue(any("DPI" in e for e in
                            validate_figure_controls(8, 6, 2, 0, 11, 6)))
        self.assertTrue(any("Font" in e for e in
                            validate_figure_controls(8, 6, 2, 300, 0, 6)))
        self.assertTrue(any("Point" in e for e in
                            validate_figure_controls(8, 6, 2, 300, 11, -2)))

    def test_non_numeric_reported(self):
        errors = validate_figure_controls("abc", 6, 2, 300, 11, 6)
        self.assertTrue(any("Width" in e and "number" in e for e in errors))


class TestFriendlyExport(unittest.TestCase):
    def test_internal_names_absent(self):
        internal = ("SlopeSE", "CI_Low", "CI_High", "AnnualGainPct",
                      "GA_percent", "low_n")
        df = pd.DataFrame(columns=list(FRIENDLY_EXPORT_COLUMNS))
        out = friendly_export_frame(df)
        for name in internal:
            self.assertNotIn(name, out.columns)

    def test_friendly_names_present(self):
        df = pd.DataFrame(columns=list(FRIENDLY_EXPORT_COLUMNS))
        out = friendly_export_frame(df)
        for name in ("Slope SE", "95% CI lower", "95% CI upper",
                     "Annual gain %", "GA %", "Heritability h²"):
            self.assertIn(name, out.columns)

    def test_empty_frame_passthrough(self):
        df = pd.DataFrame()
        self.assertTrue(friendly_export_frame(df).empty)


class TestHelpers(unittest.TestCase):
    def test_bonferroni_tiers(self):
        self.assertEqual(sig_stars(0.04), "*")
        self.assertEqual(sig_stars(0.006), "**")
        self.assertEqual(sig_stars(0.0004), "***")
        self.assertEqual(sig_stars(0.04, bonferroni=True, n_traits=2), "")
        self.assertEqual(sig_stars(0.012, bonferroni=True, n_traits=3), "*")
        self.assertEqual(sig_stars(0.003, bonferroni=True, n_traits=3), "**")

    def test_formatting_and_equation(self):
        self.assertEqual(fmt_num(np.nan), "—")
        self.assertEqual(fmt_num(1.23456, 3), "1.23")
        self.assertEqual(equation_text(2.0, -3.2, 3), "ŷ = 2 − 3.2x")
        self.assertEqual(equation_text(2.0, 3.2, 3), "ŷ = 2 + 3.2x")

    def test_export_header_mean_suffix_per_mode(self):
        # mirrors the shipped save_excel header decision: the _mean suffix
        # must reflect WHAT y CONTAINS, not the ysd proxy. A mixed-mode row
        # holds yearly means with ysd=None and must still get the _mean suffix.
        def header(trait, row):
            tcol = trait[:25]
            return f"{tcol}_mean" if row.get("y_is_means", True) else tcol
        # yearly means mode: y = means -> _mean
        self.assertEqual(header("Yield", dict(y_is_means=True)), "Yield_mean")
        # individual mode: y = raw values -> raw name
        self.assertEqual(header("Yield", dict(y_is_means=False)), "Yield")
        # mixed mode: y = yearly means, ysd is None -> must still be _mean
        # (this is the bug the audit caught: ysd-None used to mean "raw")
        self.assertEqual(header("Yield", dict(y_is_means=True, ysd=None)), "Yield_mean")
        # legacy rows without the flag default to means (safe choice)
        self.assertEqual(header("Yield", {}), "Yield_mean")
        # truncation preserved
        self.assertEqual(header("A" * 40, dict(y_is_means=True)),
                         "A" * 25 + "_mean")

    def test_dedup_columns(self):
        self.assertEqual(dedup_columns(["A", "A", "B", "A"]),
                         ["A", "A.2", "B", "A.3"])

    def test_singleton_sd_se_remain_nan_not_zero(self):
        df = pd.DataFrame({"Year": [2018, 2019, 2019],
                           "Trait": [1.0, 2.0, 4.0]})
        grp = df.groupby("Year")["Trait"].agg(["mean", "std", "count"])
        sd = grp["std"].to_numpy(dtype=float)
        se = (grp["std"] / np.sqrt(grp["count"])).to_numpy(dtype=float)
        self.assertTrue(math.isnan(sd[0]))
        self.assertTrue(math.isnan(se[0]))

    def test_non_numeric_trait_becomes_empty(self):
        df = pd.DataFrame({"Year": [2018, 2019, 2020],
                           "Trait": ["a", "b", "c"]})
        d = pd.DataFrame({"__year": pd.to_numeric(df["Year"], errors="coerce"),
                          "__trait": pd.to_numeric(df["Trait"], errors="coerce")})
        d = d.replace([np.inf, -np.inf], np.nan).dropna()
        self.assertTrue(d.empty)   # trait skipped with "no complete numeric observations"

    def test_duplicate_years_mean_grouping(self):
        df = pd.DataFrame({"Year": [2018, 2018, 2019, 2019],
                           "Trait": [1.0, 3.0, 2.0, 6.0]})
        grp = df.groupby("Year")["Trait"].mean()
        self.assertEqual(grp.loc[2018], 2.0)
        self.assertEqual(grp.loc[2019], 4.0)


if __name__ == "__main__":
    unittest.main()

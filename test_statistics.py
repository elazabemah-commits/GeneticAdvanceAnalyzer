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

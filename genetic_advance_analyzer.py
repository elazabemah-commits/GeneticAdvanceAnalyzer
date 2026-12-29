# -*- coding: utf-8 -*-
"""
=====================================================================
 GENETIC ADVANCE ANALYZER  (GAA v1.5.5)
 Regression of YEARS vs. Traits + Genetic Advance %
---------------------------------------------------------------------
 Author : Dr. Abdelhalim Khaled
          Plant Ecophysiology — University of Concepción
---------------------------------------------------------------------
 INTRODUCTION
   GAA quantifies genetic progress over time: it regresses crop traits
   on their release/evaluation year, reports the realized annual gain
   (slope b, its SE and 95 % CI), and computes the standard phenotypic
   genetic advance GA = k x h^2 x SDp with GA % = 100 x GA / Mean.
   Yearly-means mode is the default for replicated experiments;
   Individual-values mode is exploratory; a random-intercept mixed
   model (trait ~ year + (1|block)) is available for replicated designs.
---------------------------------------------------------------------
 SECOND-AUDIT UPGRADES (v1.5.5)
   * h2 IS REQUIRED: the entry starts BLANK; GA = k*h^2*SDp is
     biologically meaningless without an appropriate heritability, so a
     run is refused until a valid (0-1) h2 is supplied
   * PER-TRAIT HERITABILITY: double-click the h2 cell of the results
     table to set a trait-specific h2; GA and GA% use that value
   * INDIVIDUAL-VALUES MODE is explicitly EXPLORATORY: a warning is
     shown BEFORE running, and its inference is labelled exploratory
     (pseudoreplication risk when replicates exist within years)
   * STALE-SETTINGS GUARD: changing Y mode, selection intensity k,
     global h2, selected traits or the years column after a run flags
     "Analysis settings changed - re-run before exporting"; export
     warns and lets you abort
   * Failed run attempts CLEAR results (invalid years / invalid h2 /
     missing selections / nothing computable)
   * Exports use FRIENDLY column names plus an Analysis_settings sheet
   * Figure numeric controls are VALIDATED (> 0, columns >= 1); saving
     a figure applies the current controls first
   * RESIDUAL DIAGNOSTICS window: residuals vs fitted & vs year,
     normality warning (Jarque-Bera style), outlier flags, and a
     quadratic-curvature F test that warns when a linear year trend
     may be inadequate
 TAB 1 - DATA & ANALYSIS
   * Load CSV / Excel, paste a table, or add Years/Traits manually
   * Full data preview: ALL rows, select & delete rows (Delete key)
   * YEARS list = SINGLE selection (one X axis), TRAITS = multi-select
   * Error bars option: SD or SE on the regression points (n>=2 only)
   * Slope SE and 95% CI; significance stars on R2: * ** ***
   * Realized annual gain: b and 100*b/Mean
   * Standard genetic advance: GA = k*h^2*SDp and GA% = 100*GA/Mean
 TAB 2 - FIGURES & EXPORT
   * Professional multi-panel figures, panel tags (a)/(1), per-panel
     draggable stats box and tag, full styling control
   * Save PNG / JPG / PDF / TIFF (300+ DPI), export data + stats +
     analysis settings to Excel
=====================================================================
"""

import tkinter as tk
from tkinter import ttk, filedialog, messagebox, colorchooser, simpledialog
import numpy as np
import pandas as pd
import io
import os
import re
import math
import datetime
import warnings


def safe_sheet(name):
    return re.sub(r"[\[\]:*?/\\]", "_", str(name))[:31]

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

APP_TITLE   = "Genetic Advance Analyzer  —  Regression of Years vs Traits"
APP_VERSION = "1.5.5"

AUTHOR_NAME    = "Dr. Abdelhalim Khaled"
AUTHOR_AFFIL   = "Plant Ecophysiology — University of Concepción"
INTRO_TEXT = (
    "Genetic Advance Analyzer quantifies genetic progress over time.\n\n"
    "For each selected trait, the app regresses the trait on its "
    "release/evaluation year and reports the realized annual gain (slope b, "
    "its standard error and 95% confidence interval), R² and a two-sided "
    "slope test with significance stars. It then computes the standard "
    "phenotypic genetic advance GA = k × h² × SDp and GA % = 100 × GA / Mean, "
    "with optional trait-specific heritability.\n\n"
    "Yearly means is the default and recommended mode for replicated "
    "experiments. Individual values is exploratory (pseudoreplication "
    "risk). For replicated designs with blocks, replicates or locations, "
    "choose a random-effect column to fit a mixed model "
    "(trait ~ year + (1|block)) by REML. Residual diagnostics, a "
    "nonlinearity check, Bonferroni-adjusted stars, multi-panel "
    "publication figures and full Excel/CSV export are included.\n\n"
    "A valid heritability h² (0–1) is required before running: GA is "
    "biologically meaningless without an appropriate h²."
)

K_VALUES = {"5%  (k = 2.06)": 2.06, "10% (k = 1.76)": 1.76, "20% (k = 1.40)": 1.40}
LINE_STYLES = {"Solid": "-", "Dashed": "--", "Dash-dot": "-.", "Dotted": ":"}
MARK_STYLES = {"Circle": "o", "Square": "s", "Triangle": "^", "Diamond": "D",
               "Cross": "x", "Plus": "+", "None": ""}
BOX_PRESETS = {"Top left":    (0.03, 0.97, "left",  "top"),
               "Top right":   (0.97, 0.97, "right", "top"),
               "Bottom left": (0.03, 0.03, "left",  "bottom"),
               "Bottom right":(0.97, 0.03, "right", "bottom"),
               "Center":      (0.50, 0.50, "center","center")}
OUTLIER_Z = 3.0   # |standardized residual| above this is flagged as outlier


# ----------------------------------------------------------------------
# Statistics helpers (no scipy dependency)
# ----------------------------------------------------------------------
def _betacf(a, b, x):
    """Continued fraction for incomplete beta (Numerical Recipes)."""
    MAXIT, EPS, FPMIN = 200, 3e-14, 1e-300
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    if abs(d) < FPMIN: d = FPMIN
    d = 1.0 / d
    h = d
    for m in range(1, MAXIT + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < FPMIN: d = FPMIN
        c = 1.0 + aa / c
        if abs(c) < FPMIN: c = FPMIN
        d = 1.0 / d
        de = d * c
        h *= de
        if abs(de - 1.0) < EPS:
            break
    return h


def betai(a, b, x):
    """Regularized incomplete beta function I_x(a,b)."""
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    lbeta = (math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
             + a * np.log(x) + b * np.log(1.0 - x))
    bt = np.exp(lbeta)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def pvalue_from_r(r, n):
    """Two-tailed p-value for Pearson correlation r with n observations."""
    r = min(max(float(r), -0.999999999), 0.999999999)
    if n < 3:
        return 1.0
    t2 = r * r * (n - 2) / (1.0 - r * r)
    x = (n - 2) / ((n - 2) + t2)
    return float(np.clip(betai((n - 2) / 2.0, 0.5, x), 0.0, 1.0))


def sig_stars(p, bonferroni=False, n_traits=1):
    """Significance stars; optional Bonferroni correction divides alpha by #traits."""
    m = max(1, int(n_traits)) if bonferroni else 1
    if p <= 0.001 / m: return "***"
    if p <= 0.01  / m: return "**"
    if p <= 0.05  / m: return "*"
    return ""


def pvalue_from_t(t, df):
    """Two-tailed p-value for a t statistic with df degrees of freedom."""
    if df <= 0 or not np.isfinite(t):
        return np.nan
    t = abs(float(t))
    x = df / (df + t * t)
    return float(np.clip(betai(df / 2.0, 0.5, x), 0.0, 1.0))


def f_pvalue(f_stat, df1, df2):
    """Upper-tail p-value for an F(df1, df2) statistic via the incomplete beta."""
    if not np.isfinite(f_stat) or f_stat <= 0 or df1 <= 0 or df2 <= 0:
        return 1.0
    x = df2 / (df2 + df1 * f_stat)
    return float(np.clip(betai(df2 / 2.0, df1 / 2.0, x), 0.0, 1.0))


def tcrit_two_tailed(p, df):
    """Critical two-tailed t value found by bisection (no scipy dependency)."""
    if df <= 0 or not (0.0 < p < 1.0):
        return np.nan
    lo, hi = 0.0, 1000.0
    while pvalue_from_t(hi, df) > p and hi < 1e12:
        hi *= 2.0
    for _ in range(100):
        mid = (lo + hi) / 2.0
        if pvalue_from_t(mid, df) > p:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def regression_stats(x, y):
    """OLS slope/intercept, R2, p, slope SE and 95% CI for simple linear regression."""
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    out = dict(n=n, slope=np.nan, intercept=np.nan, yhat=np.full(n, np.nan),
               R2=np.nan, pvalue=np.nan, slope_se=np.nan,
               ci_low=np.nan, ci_high=np.nan)
    if n < 2:
        return out
    sxx = float(np.sum((x - x.mean()) ** 2))
    if sxx == 0.0:
        # all x identical: the slope is undefined (polyfit would be
        # rank-deficient and return an arbitrary lstsq value); the honest
        # constant fit is the mean of y.
        out.update(intercept=float(y.mean()), yhat=np.full(n, y.mean()))
        return out
    b, a = np.polyfit(x, y, 1)
    yhat = a + b * x
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    out.update(slope=float(b), intercept=float(a), yhat=yhat)
    if ss_tot > 0 and n >= 3:
        r2 = 1.0 - ss_res / ss_tot
        out["R2"] = float(r2)
        out["pvalue"] = pvalue_from_r(math.sqrt(max(0.0, r2)), n)
        sxx = float(np.sum((x - x.mean()) ** 2))
        se = math.sqrt(ss_res / (n - 2)) / math.sqrt(sxx) if sxx > 0 else np.nan
        crit = tcrit_two_tailed(0.05, n - 2)
        out["slope_se"] = float(se) if np.isfinite(se) else np.nan
        if np.isfinite(se) and np.isfinite(crit):
            out["ci_low"] = float(b - crit * se)
            out["ci_high"] = float(b + crit * se)
    return out


def quadratic_curvature(x, y):
    """F-test comparing the linear fit against a quadratic fit.

    Returns dict(R2_lin, R2_quad, f, p). A small p means the linear
    year trend may be inadequate (significant curvature).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    out = dict(R2_lin=np.nan, R2_quad=np.nan, f=np.nan, p=np.nan)
    if n < 4 or len(np.unique(x)) < 3:
        return out
    sst = float(np.sum((y - y.mean()) ** 2))
    if sst <= 0:
        return out
    b1, a1 = np.polyfit(x, y, 1)
    rss1 = float(np.sum((y - (a1 + b1 * x)) ** 2))
    c2, b2, a2 = np.polyfit(x, y, 2)
    rss2 = float(np.sum((y - (a2 + b2 * x + c2 * x ** 2)) ** 2))
    df1, df2 = 1, n - 3
    out["R2_lin"] = 1.0 - rss1 / sst
    out["R2_quad"] = 1.0 - rss2 / sst
    if rss2 <= 0 or df2 <= 0:
        return out
    f = max(0.0, ((rss1 - rss2) / df1) / (rss2 / df2))
    out["f"] = f
    out["p"] = f_pvalue(f, df1, df2)
    return out


def mixed_model_stats(years, values, groups):
    """Random-intercept mixed model  value ~ year + (1|group).

    For replicated designs (blocks/replicates/locations within years). The
    years slope, its SE and p-value come from REML via statsmodels MixedLM.
    Returns dict(slope, slope_se, pvalue, ci_low, ci_high, converged, n_obs,
    n_groups, R2=nan) or None when statsmodels is unavailable / the fit is
    impossible (needs >= 2 groups and >= 4 complete observations).
    """
    out = dict(slope=np.nan, slope_se=np.nan, pvalue=np.nan, R2=np.nan,
               ci_low=np.nan, ci_high=np.nan, converged=False,
               n_obs=0, n_groups=0)
    try:
        import statsmodels.api as sm
        from statsmodels.regression.mixed_linear_model import MixedLM
    except ImportError:
        return None
    d = pd.DataFrame({"__y": np.asarray(values, dtype=float),
                      "__x": np.asarray(years, dtype=float),
                      "__g": np.asarray(groups)}).dropna()
    if len(d) < 4 or d["__g"].nunique() < 2 or d["__x"].nunique() < 2:
        return None
    d = d.copy()
    d["__g"] = pd.Categorical(d["__g"]).codes
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fit = MixedLM(d["__y"], sm.add_constant(d[["__x"]]),
                          groups=d["__g"]).fit(reml=True, method="lbfgs")
    except Exception:
        return None
    slope = float(fit.params["__x"])
    se = float(fit.bse["__x"])
    # MixedLM reports z-based inference: normal-approximation 95% CI.
    out.update(slope=slope, slope_se=se,
               pvalue=float(fit.pvalues["__x"]), converged=bool(fit.converged),
               n_obs=len(d), n_groups=int(d["__g"].nunique()),
               ci_low=slope - 1.96 * se, ci_high=slope + 1.96 * se)
    return out


def residual_stats(x, y):
    """Residuals from the OLS fit plus normality and outlier diagnostics.

    Normality uses a Jarque-Bera style statistic (skewness/kurtosis of
    the residuals); its p-value is the chi-square(df=2) survival
    function exp(-JB/2). Outliers are points with |internally studentized
    residual| > OUTLIER_Z (each residual divided by its own standard error,
    so one extreme year cannot mask itself by inflating the residual SD).
    """
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = len(x)
    out = dict(x=x, residuals=np.full(n, np.nan), fitted=np.full(n, np.nan),
               std_resid=np.full(n, np.nan), jb_stat=np.nan, jb_p=np.nan,
               outliers=[])
    if n < 4:
        return out
    st = regression_stats(x, y)
    resid = y - st["yhat"]
    s = math.sqrt(float(np.sum(resid ** 2)) / (n - 2))
    # internally studentized: divide by s*sqrt(1 - leverage_i); the simple
    # resid/s form lets one extreme year mask itself (its z is capped below
    # OUTLIER_Z for typical panels no matter how extreme the observation is).
    xbar = x.mean()
    sxx = float(np.sum((x - xbar) ** 2))
    lev = (1.0 / n + (x - xbar) ** 2 / sxx) if sxx > 0 else np.full(n, 1.0 / n)
    denom = s * np.sqrt(np.clip(1.0 - lev, 1e-12, None))
    std = resid / denom if s > 0 else np.full(n, np.nan)
    m2 = float(np.mean(resid ** 2))
    skew = float(np.mean(resid ** 3)) / m2 ** 1.5 if m2 > 0 else 0.0
    kurt = float(np.mean(resid ** 4)) / m2 ** 2 - 3.0 if m2 > 0 else 0.0
    jb = n / 6.0 * (skew ** 2 + kurt ** 2 / 4.0)
    out.update(x=x, residuals=resid, fitted=st["yhat"], std_resid=std,
               jb_stat=jb, jb_p=math.exp(-jb / 2.0),
               outliers=[i for i in range(n)
                         if np.isfinite(std[i]) and abs(std[i]) > OUTLIER_Z])
    return out


def mean_sd(values):
    """Sample mean and sample SD, returning NaN when undefined."""
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values)]
    if len(values) == 0:
        return np.nan, np.nan
    sd = float(np.std(values, ddof=1)) if len(values) >= 2 else np.nan
    return float(np.mean(values)), sd


def trend_label(slope, mean):
    """Direction of the year trend; numerical noise around zero counts as '='."""
    if not np.isfinite(slope):
        return "="
    scale = abs(mean) if np.isfinite(mean) else 1.0
    tol = 1e-9 * max(1.0, scale)
    if slope > tol:
        return "↑ gain"
    if slope < -tol:
        return "↓ decline"
    return "="


def genetic_advance_metrics(slope, mean, sdp, k, h2):
    """Realized annual gain and standard phenotypic-selection genetic advance."""
    mean_ok = np.isfinite(mean) and abs(mean) > 1e-12
    annual_gain = float(slope) if np.isfinite(slope) else np.nan
    annual_gain_pct = 100.0 * annual_gain / mean if mean_ok else np.nan
    if np.isfinite(sdp) and np.isfinite(h2):
        ga = float(k * h2 * sdp)
        ga_pct = 100.0 * ga / mean if mean_ok else np.nan
    else:
        ga = ga_pct = np.nan
    return dict(AnnualGain=annual_gain, AnnualGainPct=annual_gain_pct,
                GA=ga, GAPct=ga_pct)


def validate_heritability(text):
    """Parse an h2 string; return a float in [0, 1] or None when invalid."""
    try:
        v = float(str(text).strip())
    except (TypeError, ValueError):
        return None
    if not math.isfinite(v) or not (0.0 <= v <= 1.0):
        return None
    return v


def validate_figure_controls(width, height, ncols, dpi, fontsize, pointsize):
    """Validate numeric figure controls; return a list of error strings."""
    checks = [("Width (in)", width, float, lambda v: v > 0),
              ("Height (in)", height, float, lambda v: v > 0),
              ("Columns", ncols, int, lambda v: v >= 1),
              ("DPI", dpi, int, lambda v: v > 0),
              ("Font size", fontsize, float, lambda v: v > 0),
              ("Point size", pointsize, float, lambda v: v > 0)]
    errors = []
    for name, raw, cast, ok in checks:
        try:
            v = cast(str(raw).strip())
        except (TypeError, ValueError):
            errors.append(f"{name}: must be a number")
            continue
        if not ok(v):
            errors.append(f"{name}: must be a number {'>= 1' if (cast is int and name == 'Columns') else '> 0'}")
    return errors


def _int_from_entry(text):
    """Cast a possibly decimal entry (e.g. '11.5') to int for figure params."""
    return int(float(str(text).strip()))


def snapshot_settings(y_mode, k, h2_global, years, traits, random=None):
    """Immutable record of the analysis settings at run time (staleness checks)."""
    return dict(y_mode=y_mode, k=k, h2_global=h2_global,
                years=years, traits=tuple(traits), random=random)


def detect_stale(snapshot, y_mode, k, h2_global, years, traits, random=None):
    """Return the list of setting names that changed since the snapshot."""
    if not snapshot:
        return []
    changes = []
    if snapshot.get("y_mode") != y_mode:
        changes.append("Y-values mode")
    if snapshot.get("k") != k:
        changes.append("selection intensity k")
    if snapshot.get("h2_global") != h2_global:
        changes.append("heritability h²")
    if snapshot.get("years") != years:
        changes.append("YEARS column")
    if tuple(snapshot.get("traits", ())) != tuple(traits):
        changes.append("selected traits")
    cur_rand = None if random in (None, "", "None") else random
    if snapshot.get("random", None) != cur_rand:
        changes.append("random-effect column")
    return changes


def fmt_num(value, digits=4, na="—"):
    """Format a number with significant digits; preserve undefined values as a dash."""
    try:
        if pd.isna(value):
            return na
        return f"{float(value):.{digits}g}"
    except (TypeError, ValueError):
        return na


def equation_text(intercept, slope, digits=4):
    """Regression equation with a proper minus sign for negative slopes."""
    a = f"{float(intercept):.{digits}g}"
    b_abs = f"{abs(float(slope)):.{digits}g}"
    sign = "−" if float(slope) < 0 else "+"
    return f"ŷ = {a} {sign} {b_abs}x"


def dedup_columns(columns):
    """Make column names unique, preserving order and Excel-safe text."""
    seen, out = {}, []
    for i, col in enumerate(columns, 1):
        base = str(col).strip() or f"Column_{i}"
        if base not in seen:
            seen[base] = 1
            out.append(base)
        else:
            seen[base] += 1
            out.append(f"{base}.{seen[base]}")
    return out


# ----------------------------------------------------------------------
# Export helpers
# ----------------------------------------------------------------------
FRIENDLY_EXPORT_COLUMNS = {
    "Factor": "Years column",
    "Trait": "Trait",
    "Levels": "n year levels",
    "Intercept": "Intercept a",
    "Slope": "Slope b",
    "SlopeSE": "Slope SE",
    "CI_Low": "95% CI lower",
    "CI_High": "95% CI upper",
    "low_n": "Low-n flag",
    "R2": "R²",
    "pvalue": "p-value",
    "Sig": "Significance",
    "Trend": "Trend",
    "Mean": "Mean",
    "SD": "SDp",
    "k": "Selection intensity k",
    "h2": "Heritability h²",
    "AnnualGain": "Annual gain",
    "AnnualGainPct": "Annual gain %",
    "GA": "Genetic advance (GA)",
    "GA_percent": "GA %",
    "Mode": "Y-values mode",
}


def settings_sheet_rows(version, when, source, run_settings, results):
    """Pure builder for the Analysis_settings sheet (headless-testable).

    `source` is the fallback input-source label used only when the run
    settings do not already record one.
    """
    s = run_settings or {}
    h2_map = "; ".join(f"{r['Trait']}={r['h2']:.4g}" for r in results)
    return [
        ("Software", f"Genetic Advance Analyzer v{version}"),
        ("Date / time", when),
        ("Input source", s.get("source") or source or "—"),
        ("Years column (X)", s.get("years", "—")),
        ("Y-values mode", s.get("y_mode", "—")),
        ("Random effect column", s.get("random", "None")),
        ("Selection intensity k", s.get("k", "—")),
        ("Heritability h² (global at run)", s.get("h2_global", "—")),
        ("Heritability h² (per trait, current)", h2_map or "—"),
        ("Bonferroni correction", "ON" if s.get("bonferroni") else "OFF"),
        ("Number of selected traits", s.get("n_traits", "—")),
        ("Selected traits", ", ".join(s.get("traits", [])) or "—"),
    ]


def friendly_export_frame(results_df):
    """Rename internal result columns to user-friendly export names."""
    if results_df is None:
        return results_df
    rename = {c: FRIENDLY_EXPORT_COLUMNS.get(c, c) for c in results_df.columns}
    return results_df.rename(columns=rename)


# ----------------------------------------------------------------------
# Scrollable frame helper
# ----------------------------------------------------------------------
class ScrollFrame(ttk.Frame):
    def __init__(self, master, *a, **kw):
        super().__init__(master, *a, **kw)
        self.canvas = tk.Canvas(self, highlightthickness=0)
        vsb = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.inner = ttk.Frame(self.canvas)
        self.inner.bind("<Configure>",
                        lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self._win = self.canvas.create_window((0, 0), window=self.inner, anchor="nw")
        self.canvas.bind("<Configure>",
                         lambda e: self.canvas.itemconfigure(self._win, width=e.width))
        self.canvas.configure(yscrollcommand=vsb.set)
        self.canvas.pack(side="left", fill="both", expand=True)
        vsb.pack(side="right", fill="y")
        self.canvas.bind_all("<MouseWheel>", self._on_wheel)
        self.canvas.bind_all("<Button-4>", lambda e: self._on_wheel_linux(e, -1))
        self.canvas.bind_all("<Button-5>", lambda e: self._on_wheel_linux(e, 1))

    def _wheel_target_ok(self, e):
        w = self.winfo_containing(e.x_root, e.y_root)
        return w is not None and str(w).startswith(str(self.inner))

    def _on_wheel(self, e):
        if self._wheel_target_ok(e):
            try:
                self.canvas.yview_scroll(int(-1 * (e.delta / 120)), "units")
            except Exception:
                pass

    def _on_wheel_linux(self, e, direction):
        if self._wheel_target_ok(e):
            try:
                self.canvas.yview_scroll(direction, "units")
            except Exception:
                pass

    def destroy(self):
        # bind_all is app-global: release the wheel bindings so repeated
        # create/destroy cycles cannot pile up handlers.
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            try:
                self.canvas.unbind_all(seq)
            except Exception:
                pass
        super().destroy()


# ----------------------------------------------------------------------
# Main application
# ----------------------------------------------------------------------
class GAApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title(f"{APP_TITLE}  v{APP_VERSION}")
        self.geometry("1300x820")
        self.minsize(1100, 680)

        self.df          = pd.DataFrame()
        self.years       = []          # the single Years column (X axis)
        self.traits      = []
        self.results     = []
        self.results_df  = pd.DataFrame()
        self._n_selected_traits = 0
        self._individual_mode   = False
        self.fig_configs = {}
        self.current_fig = None
        self._anns       = []          # (ax, annotation, trait) refs: stats boxes
        self._tag_anns   = []          # (ax, annotation, trait) refs: panel tags
        self._drag_ann   = None
        self._drag_ax    = None
        self._drag_trait = None        # which panel is being dragged
        self._drag_kind  = None        # "box" or "tag"
        self._source_name = ""         # file name / paste / manual, for export sheet
        self._settings_snapshot = None # settings at last successful run (staleness)
        self._last_run_settings = {}   # settings record for the Excel export sheet
        self.stale_var = tk.StringVar(value="")

        try:
            from tkinter import font as _tkfont
            self.ui_font = "Segoe UI" if "Segoe UI" in _tkfont.families(self) else "TkDefaultFont"
        except Exception:
            self.ui_font = "TkDefaultFont"

        self.nb = ttk.Notebook(self)
        self.nb.pack(fill="both", expand=True)
        tab1, tab2 = ttk.Frame(self.nb), ttk.Frame(self.nb)
        self.nb.add(tab1, text="  1  |  Data & Genetic Advance Analysis  ")
        self.nb.add(tab2, text="  2  |  Figures & Export  ")
        self.nb.add(self._build_about_tab(), text="  3  |  About  ")
        self._build_tab1(tab1)
        self._build_tab2(tab2)

        self.status = tk.StringVar(value="Ready — load or paste data to begin.")
        ttk.Label(self, textvariable=self.status, anchor="w",
                  relief="sunken", padding=(6, 3)).pack(side="bottom", fill="x")

    # ==================================================================
    # TAB 3 - ABOUT / INTRODUCTION
    # ==================================================================
    def _build_about_tab(self):
        frame = ttk.Frame(self.nb, padding=24)
        ttk.Label(frame, text="Genetic Advance Analyzer", 
                  font=(self.ui_font, 18, "bold")).pack(anchor="w")
        ttk.Label(frame, text=f"Version {APP_VERSION}",
                  font=(self.ui_font, 11)).pack(anchor="w", pady=(2, 12))
        ttk.Separator(frame).pack(fill="x", pady=(0, 12))
        ttk.Label(frame, text=INTRO_TEXT, wraplength=760, justify="left",
                  font=(self.ui_font, 10)).pack(anchor="w")
        ttk.Separator(frame).pack(fill="x", pady=16)
        ttk.Label(frame, text="Author", font=(self.ui_font, 10, "bold")).pack(anchor="w")
        ttk.Label(frame, text=AUTHOR_NAME, font=(self.ui_font, 11)).pack(anchor="w")
        ttk.Label(frame, text=AUTHOR_AFFIL, font=(self.ui_font, 10)).pack(anchor="w")
        return frame

    # ==================================================================
    # TAB 1
    # ==================================================================
    def _build_tab1(self, parent):
        paned = ttk.PanedWindow(parent, orient="horizontal")
        paned.pack(fill="both", expand=True)

        # ---------------- LEFT: data + full preview with row deletion ----------------
        left = ttk.Frame(paned, padding=8)
        paned.add(left, weight=1)

        ttk.Label(left, text="DATA SOURCE", font=(self.ui_font, 10, "bold")).pack(anchor="w")
        brow = ttk.Frame(left); brow.pack(fill="x", pady=(4, 2))
        ttk.Button(brow, text="Load CSV / Excel…", command=self.load_file).pack(side="left", fill="x", expand=True)
        ttk.Button(brow, text="Paste Table…", command=self.paste_table).pack(side="left", fill="x", expand=True, padx=(4, 0))
        brow2 = ttk.Frame(left); brow2.pack(fill="x", pady=(2, 4))
        ttk.Button(brow2, text="+ Add Years",   command=lambda: self.add_column(is_factor=True)).pack(side="left", fill="x", expand=True)
        ttk.Button(brow2, text="+ Add Trait",   command=lambda: self.add_column(is_factor=False)).pack(side="left", fill="x", expand=True, padx=(4, 0))

        ttk.Label(left, text="DATA PREVIEW  (ALL rows — select rows & delete)",
                  font=(self.ui_font, 10, "bold")).pack(anchor="w", pady=(6, 2))
        pv = ttk.Frame(left)
        pv.pack(fill="both", expand=True)
        self.preview = ttk.Treeview(pv, columns=(), show="headings", selectmode="extended")
        pvsb = ttk.Scrollbar(pv, orient="vertical", command=self.preview.yview)
        phsb = ttk.Scrollbar(pv, orient="horizontal", command=self.preview.xview)
        self.preview.configure(yscrollcommand=pvsb.set, xscrollcommand=phsb.set)
        self.preview.pack(side="left", fill="both", expand=True)
        pvsb.pack(side="right", fill="y")
        phsb.pack(side="bottom", fill="x")
        self.preview.bind("<Delete>", lambda e: self.delete_rows())
        self.preview.bind("<Control-a>", self._select_all_preview)
        self.preview.bind("<Control-A>", self._select_all_preview)
        drow = ttk.Frame(left); drow.pack(fill="x", pady=(4, 0))
        ttk.Button(drow, text="🗑 Delete Selected Row(s)", command=self.delete_rows)\
            .pack(side="left", fill="x", expand=True)
        ttk.Label(drow, text="(or press Delete key)", font=(self.ui_font, 8, "italic"))\
            .pack(side="left", padx=6)

        # ---------------- RIGHT: selection + options + results ----------------
        right = ttk.Frame(paned, padding=8)
        paned.add(right, weight=2)
        rpaned = ttk.PanedWindow(right, orient="vertical")
        rpaned.pack(fill="both", expand=True)
        top = ttk.Frame(rpaned, padding=(0, 0, 0, 4))
        rpaned.add(top, weight=1)

        lists = ttk.Frame(top)
        lists.pack(fill="both", expand=True)

        fac_frame = ttk.LabelFrame(lists, text=" YEARS ONLY (X axis) — single selection ", padding=6)
        fac_frame.pack(side="left", fill="both", expand=True, padx=(0, 4))
        self.fac_list = tk.Listbox(fac_frame, selectmode="browse", exportselection=False,
                                   activestyle="dotbox", font=("Consolas", 10), height=8)
        self.fac_list.pack(fill="both", expand=True)
        self.fac_list.bind("<<ListboxSelect>>", lambda e: self._on_setting_changed())
        ttk.Label(fac_frame, text="Only ONE year column is used as X.",
                  font=(self.ui_font, 8, "italic")).pack(anchor="w", pady=(4, 0))

        tr_frame = ttk.LabelFrame(lists, text=" TRAITS (Y axis) — multi-select ", padding=6)
        tr_frame.pack(side="left", fill="both", expand=True, padx=(4, 0))
        self.tr_list = tk.Listbox(tr_frame, selectmode="extended", exportselection=False,
                                  activestyle="dotbox", font=("Consolas", 10))
        self.tr_list.pack(fill="both", expand=True)
        self._bind_list_keys(self.tr_list)
        self.tr_list.bind("<<ListboxSelect>>", lambda e: self._on_setting_changed())
        ttk.Button(tr_frame, text="Select All (Ctrl+A / Ctrl+D)",
                   command=lambda: self._select_all(self.tr_list)).pack(fill="x", pady=(4, 0))

        ttk.Label(top,
                  text=("Traits: left-click select • Ctrl+click deselect • Shift+click range • "
                        "Ctrl+A / Ctrl+D = select all traits"),
                  font=(self.ui_font, 8, "italic")).pack(anchor="w", pady=(4, 0))

        opt = ttk.LabelFrame(top, text=" FIGURE & ANALYSIS OPTIONS ", padding=8)
        opt.pack(fill="x", pady=(6, 0))
        self.var_mult = tk.BooleanVar(value=False)
        ttk.Checkbutton(opt, text="Bonferroni correction (α ÷ #traits)",
                        variable=self.var_mult,
                        command=self.on_mult_toggle).grid(row=0, column=0, sticky="w")
        ttk.Label(opt, text="Regression Y values:").grid(row=0, column=1, sticky="w", padx=(16, 2))
        self.y_mode_var = tk.StringVar(value="Yearly means")
        ttk.Combobox(opt, textvariable=self.y_mode_var, state="readonly", width=17,
                     values=["Yearly means", "Individual values"]).grid(row=0, column=2, sticky="w")
        ttk.Label(opt, text="Random effect (block/rep):").grid(row=0, column=3, sticky="w", padx=(16, 2))
        self.rand_var = tk.StringVar(value="None")
        self.rand_combo = ttk.Combobox(opt, textvariable=self.rand_var, state="readonly",
                                       width=14, values=["None"])
        self.rand_combo.grid(row=0, column=4, sticky="w")
        self.rand_combo.bind("<<ComboboxSelected>>",
                             lambda e: self._on_setting_changed())
        ttk.Label(opt, text="Mixed model: trait ~ year + (1|block)").grid(
            row=0, column=5, sticky="w", padx=8)
        ttk.Label(opt, text="Selection intensity:").grid(row=1, column=0, sticky="w", pady=(6, 0))
        self.k_var = tk.StringVar(value=list(K_VALUES)[0])
        ttk.Combobox(opt, textvariable=self.k_var, values=list(K_VALUES),
                     state="readonly", width=16).grid(row=1, column=1, sticky="w", pady=(6, 0))
        ttk.Label(opt,
                  text=("Annual Gain % = 100×b/Mean  |  * p≤0.05, ** p≤0.01, *** p≤0.001 "
                        "(ns = no stars). Bonferroni: thresholds ÷ #selected traits."),
                  font=(self.ui_font, 8, "italic")).grid(row=1, column=2, columnspan=2, sticky="w", padx=10, pady=(6, 0))
        ttk.Label(opt, text="Heritability h² (0–1):").grid(row=2, column=0, sticky="w", pady=(6, 0))
        # v1.5.5: h2 starts BLANK — GA is biologically meaningless without h2.
        self.h2_var = tk.StringVar(value="")
        ttk.Entry(opt, textvariable=self.h2_var, width=8).grid(row=2, column=1, sticky="w", pady=(6, 0))
        ttk.Label(opt, text=("GA = k×h²×SDp  |  GA % = 100×GA/Mean  —  REQUIRED; GA is biologically "
                             "meaningless without an appropriate h²."),
                  font=(self.ui_font, 8, "italic")).grid(row=2, column=2, sticky="w", padx=10, pady=(6, 0))

        # v1.5.5 second-audit: track Y mode / k / h2 changes for the stale guard
        self.y_mode_var.trace_add("write", lambda *a: self._on_setting_changed())
        self.k_var.trace_add("write", lambda *a: self._on_setting_changed())
        self.h2_var.trace_add("write", lambda *a: self._on_setting_changed())

        brun = ttk.Frame(top); brun.pack(fill="x", pady=(8, 0))
        ttk.Button(brun, text="▶  RUN REGRESSION + GENETIC ADVANCE ANALYSIS",
                   command=self.run_analysis).pack(side="left", fill="x", expand=True)
        ttk.Button(brun, text="Export Results…", command=self.export_results).pack(side="left", padx=(6, 0))

        bottom = ttk.Frame(rpaned, padding=(0, 4, 0, 0))
        rpaned.add(bottom, weight=1)
        ttk.Label(bottom, text="RESULTS TABLE  (Years × Trait)",
                  font=(self.ui_font, 10, "bold")).pack(anchor="w")
        cols = ("Years", "Trait", "Levels", "Slope b", "Slope SE", "95% CI", "Intercept a",
                "R²", "p-value", "Sig.", "Trend", "Mean", "SDp", "k", "h²",
                "Annual Gain", "Annual Gain %", "GA", "GA %")
        self.res_tree = ttk.Treeview(bottom, columns=cols, show="headings", height=8,
                                     selectmode="browse")
        for c in cols:
            self.res_tree.heading(c, text=c)
            self.res_tree.column(c, width=80, anchor="center")
        self.res_tree.column("Years", width=70); self.res_tree.column("Trait", width=110)
        self.res_tree.column("Trend", width=95); self.res_tree.column("95% CI", width=135)
        vsb = ttk.Scrollbar(bottom, orient="vertical", command=self.res_tree.yview)
        hsb = ttk.Scrollbar(bottom, orient="horizontal", command=self.res_tree.xview)
        self.res_tree.configure(yscrollcommand=vsb.set, xscrollcommand=hsb.set)
        self.res_tree.pack(side="left", fill="both", expand=True)
        vsb.pack(side="right", fill="y")
        hsb.pack(side="bottom", fill="x")
        self.res_tree.bind("<Double-Button-1>", self._edit_h2_cell)
        tk.Label(bottom, textvariable=self.stale_var, fg="#b00000",
                 font=(self.ui_font, 9, "italic"), anchor="w").pack(anchor="w", pady=(2, 0))
        ttk.Label(bottom,
                  text=("Double-click an h² cell to set a TRAIT-SPECIFIC heritability. "
                        "'Yearly means' tests k yearly means; 'Individual values' is EXPLORATORY "
                        "(assumes independence; pseudoreplication risk). GA uses h². Direction: ↑/↓."),
                  font=(self.ui_font, 8, "italic"), wraplength=900, justify="left").pack(anchor="w", pady=(2, 0))
        bres = ttk.Frame(bottom); bres.pack(fill="x", pady=(4, 0))
        ttk.Button(bres, text="🔎 Residual diagnostics & linearity check…",
                   command=self.open_diagnostics).pack(side="left")
        ttk.Label(bres, text="Residuals vs fitted / vs year, normality, outliers, curvature.",
                  font=(self.ui_font, 8, "italic")).pack(side="left", padx=8)

    def _bind_list_keys(self, lb):
        for seq in ("<Control-a>", "<Control-A>", "<Control-d>", "<Control-D>"):
            lb.bind(seq, lambda e, l=lb: self._select_all(l))

    def _select_all(self, lb):
        try:
            lb.selection_set(0, "end")
        except tk.TclError:
            pass  # empty widget
        self._on_setting_changed()
        return "break"

    # ==================================================================
    # Stale-settings guard (Priority 1)
    # ==================================================================
    def _on_setting_changed(self):
        """Flag 're-run before exporting' when analysis settings move after a run."""
        if not self.results or not self._settings_snapshot:
            self.stale_var.set("")
            return
        years, trs = self._selections()
        changes = detect_stale(
            self._settings_snapshot,
            self.y_mode_var.get(),
            K_VALUES.get(self.k_var.get()),
            validate_heritability(self.h2_var.get()),
            years, trs,
            random=None if self.rand_var.get() in ("", "None")
            else self.rand_var.get())
        if changes:
            self.stale_var.set("⚠ Analysis settings changed — re-run before exporting. "
                               "Changed: " + ", ".join(changes) + ".")
        else:
            self.stale_var.set("")

    def _warn_if_stale(self):
        """Return True if export may proceed (no staleness or user accepts the risk)."""
        if not self.stale_var.get():
            return True
        return messagebox.askyesno(
            "Analysis settings changed",
            self.stale_var.get()
            + "\n\nThe exported numbers may not match the current controls. Export anyway?")

    # ==================================================================
    # TAB 2
    # ==================================================================
    def _build_tab2(self, parent):
        paned = ttk.PanedWindow(parent, orient="horizontal")
        paned.pack(fill="both", expand=True)

        ctl_wrap = ScrollFrame(paned)
        paned.add(ctl_wrap, weight=0)
        ctl = ctl_wrap.inner
        ctl.columnconfigure(1, weight=1)

        row = 0
        ttk.Label(ctl, text="FIGURES", font=(self.ui_font, 11, "bold")).grid(row=row, column=0, columnspan=3, sticky="w", pady=(2, 4)); row += 1
        ttk.Label(ctl, text="Figure:").grid(row=row, column=0, sticky="w")
        self.fig_var = tk.StringVar()
        self.fig_combo = ttk.Combobox(ctl, textvariable=self.fig_var, state="readonly")
        self.fig_combo.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        self.fig_combo.bind("<<ComboboxSelected>>", lambda e: self.on_fig_change())

        ttk.Label(ctl, text="Main title:").grid(row=row, column=0, sticky="w")
        self.e_title = ttk.Entry(ctl); self.e_title.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        ttk.Label(ctl, text="X axis title:").grid(row=row, column=0, sticky="w")
        self.e_x = ttk.Entry(ctl); self.e_x.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=6); row += 1
        ttk.Label(ctl, text="STATS BOX  (equation + R²)",
                  font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        self.var_box = tk.BooleanVar(value=True)
        ttk.Checkbutton(ctl, text="Show stats box (like legend)", variable=self.var_box)\
            .grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        self.var_eq = tk.BooleanVar(value=True)
        self.var_r2 = tk.BooleanVar(value=True)
        ttk.Checkbutton(ctl, text="Box shows regression equation", variable=self.var_eq)\
            .grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Checkbutton(ctl, text="Box shows R² (with significance stars)", variable=self.var_r2)\
            .grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Label(ctl, text="Position:").grid(row=row, column=0, sticky="w")
        self.boxpos_var = tk.StringVar(value="Top left")
        self.boxpos_combo = ttk.Combobox(ctl, textvariable=self.boxpos_var, state="readonly",
                     values=list(BOX_PRESETS) + ["Custom (drag with mouse)"])
        self.boxpos_combo.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        self.boxpos_combo.bind("<<ComboboxSelected>>", lambda e: self.on_box_preset())
        ttk.Label(ctl, text=("Tip: drag the stats box and the (a)/(1) tag of EACH panel "
                             "independently with the mouse."),
                  font=(self.ui_font, 8, "italic"), wraplength=210)\
            .grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Button(ctl, text="Reset box & tag positions (all panels)",
                   command=self.reset_positions)\
            .grid(row=row, column=0, columnspan=3, sticky="ew", pady=(2, 0)); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=6); row += 1
        ttk.Label(ctl, text="ERROR BARS", font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Label(ctl, text="Type:").grid(row=row, column=0, sticky="w")
        self.err_var2 = tk.StringVar(value="None")
        self.err_combo = ttk.Combobox(ctl, textvariable=self.err_var2, state="readonly", width=8,
                                      values=["None", "SD", "SE"])
        self.err_combo.grid(row=row, column=1, sticky="w", pady=1); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=6); row += 1
        ttk.Label(ctl, text="PANEL TAGS (a)(b)(c) / (1)(2)(3)",
                  font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        self.tag_var = tk.StringVar(value="Letters (a)")
        ttk.Combobox(ctl, textvariable=self.tag_var, state="readonly",
                     values=["None", "Letters (a)", "Numbers (1)"]).grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=6); row += 1
        ttk.Label(ctl, text="PER-PANEL STYLE", font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Label(ctl, text="Panel (trait):").grid(row=row, column=0, sticky="w")
        self.sub_var = tk.StringVar()
        self.sub_combo = ttk.Combobox(ctl, textvariable=self.sub_var, state="readonly")
        self.sub_combo.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        self.sub_combo.bind("<<ComboboxSelected>>", lambda e: self.on_sub_change())
        ttk.Label(ctl, text="Y title:").grid(row=row, column=0, sticky="w")
        self.e_y = ttk.Entry(ctl); self.e_y.grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        ttk.Label(ctl, text="Line:").grid(row=row, column=0, sticky="w")
        self.line_var = tk.StringVar(value="Solid")
        ttk.Combobox(ctl, textvariable=self.line_var, state="readonly",
                     values=list(LINE_STYLES)).grid(row=row, column=1, sticky="ew", pady=1)
        self.color_btn = tk.Button(ctl, text="Color", width=7, command=self.pick_color)
        self.color_btn.grid(row=row, column=2, padx=(4, 0)); row += 1
        ttk.Label(ctl, text="Marker:").grid(row=row, column=0, sticky="w")
        self.mark_var = tk.StringVar(value="Circle")
        ttk.Combobox(ctl, textvariable=self.mark_var, state="readonly",
                     values=list(MARK_STYLES)).grid(row=row, column=1, columnspan=2, sticky="ew", pady=1); row += 1
        ttk.Button(ctl, text="Apply Style to this Panel",
                   command=self.apply_sub_style).grid(row=row, column=0, columnspan=3, sticky="ew", pady=(4, 0)); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=6); row += 1
        ttk.Label(ctl, text="FIGURE SIZE & LAYOUT", font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Label(ctl, text="Width (in):").grid(row=row, column=0, sticky="w")
        self.e_w = ttk.Entry(ctl, width=8); self.e_w.insert(0, "8.0"); self.e_w.grid(row=row, column=1, sticky="w", pady=1)
        ttk.Label(ctl, text="Height (in):").grid(row=row, column=2, sticky="w")
        self.e_h = ttk.Entry(ctl, width=8); self.e_h.insert(0, "6.0"); self.e_h.grid(row=row, column=2, sticky="e", pady=1); row += 1
        ttk.Label(ctl, text="Columns:").grid(row=row, column=0, sticky="w")
        self.e_cols = ttk.Entry(ctl, width=8); self.e_cols.insert(0, "2"); self.e_cols.grid(row=row, column=1, sticky="w", pady=1)
        ttk.Label(ctl, text="DPI:").grid(row=row, column=2, sticky="w")
        self.e_dpi = ttk.Entry(ctl, width=8); self.e_dpi.insert(0, "300"); self.e_dpi.grid(row=row, column=2, sticky="e", pady=1); row += 1
        ttk.Label(ctl, text="Font size:").grid(row=row, column=0, sticky="w")
        self.e_fs = ttk.Entry(ctl, width=8); self.e_fs.insert(0, "11"); self.e_fs.grid(row=row, column=1, sticky="w", pady=1)
        ttk.Label(ctl, text="Point size:").grid(row=row, column=2, sticky="w")
        self.e_ps = ttk.Entry(ctl, width=8); self.e_ps.insert(0, "6"); self.e_ps.grid(row=row, column=2, sticky="e", pady=1); row += 1
        self.var_grid = tk.BooleanVar(value=True)
        ttk.Checkbutton(ctl, text="Grid", variable=self.var_grid).grid(row=row, column=0, sticky="w")
        self.var_leg = tk.BooleanVar(value=True)
        ttk.Checkbutton(ctl, text="Legend", variable=self.var_leg).grid(row=row, column=1, sticky="w"); row += 1
        ttk.Button(ctl, text="✔  UPDATE FIGURE", command=self.update_figure)\
            .grid(row=row, column=0, columnspan=3, sticky="ew", ipady=4, pady=(8, 0)); row += 1

        ttk.Separator(ctl).grid(row=row, column=0, columnspan=3, sticky="ew", pady=8); row += 1
        ttk.Label(ctl, text="EXPORT", font=(self.ui_font, 9, "bold")).grid(row=row, column=0, columnspan=3, sticky="w"); row += 1
        ttk.Button(ctl, text="💾 Save Figure as Image…", command=self.save_image)\
            .grid(row=row, column=0, columnspan=3, sticky="ew", pady=1); row += 1
        ttk.Button(ctl, text="💾 Save Data + Stats as Excel…", command=self.save_excel)\
            .grid(row=row, column=0, columnspan=3, sticky="ew", pady=1); row += 1

        # ---------------- RIGHT: canvas ----------------
        right = ttk.Frame(paned)
        paned.add(right, weight=3)
        self.mpl_fig = Figure(figsize=(7, 5), tight_layout=True)
        self.canvas = FigureCanvasTkAgg(self.mpl_fig, master=right)
        self.toolbar = NavigationToolbar2Tk(self.canvas, right)
        self.toolbar.update()
        self.toolbar.pack(side="top", fill="x")
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        # mouse drag support for the stats box
        self.canvas.mpl_connect("button_press_event",   self._box_press)
        self.canvas.mpl_connect("motion_notify_event",  self._box_drag)
        self.canvas.mpl_connect("button_release_event", self._box_release)

    # ==================================================================
    # DATA INPUT / PREVIEW
    # ==================================================================
    def load_file(self):
        path = filedialog.askopenfilename(
            title="Load data file",
            filetypes=[("Data files", "*.csv *.xlsx *.txt"), ("All files", "*.*")])
        if not path:
            return
        try:
            df = pd.read_excel(path) if path.lower().endswith((".xlsx", ".xls")) else pd.read_csv(path)
        except Exception as e:
            messagebox.showerror("Load error", f"Could not read file:\n{e}")
            return
        self.set_data(df, f"Loaded: {os.path.basename(path)}")
        self._source_name = os.path.basename(path)

    def paste_table(self):
        win = tk.Toplevel(self); win.title("Paste data table"); win.geometry("560x420")
        ttk.Label(win, text=("Paste a table with headers (tab or comma separated).\n"
                             "First column may be the Years column.")).pack(anchor="w", padx=8, pady=6)
        txt = tk.Text(win, wrap="none", font=("Consolas", 9))
        txt.pack(fill="both", expand=True, padx=8)
        txt.insert("1.0", "Year\tTraitA\tTraitB\n2019\t12.5\t88.2\n2020\t14.1\t91.5\n2021\t15.8\t95.0")
        def ok():
            raw = txt.get("1.0", "end").strip()
            win.destroy()
            if not raw:
                return
            try:
                df = pd.read_csv(io.StringIO(raw), sep=None, engine="python")
            except Exception as e:
                messagebox.showerror("Parse error", f"Could not parse table:\n{e}")
                return
            self.set_data(df, "Data pasted")
            self._source_name = "pasted table"
        ttk.Button(win, text="OK", command=ok).pack(pady=6)

    def add_column(self, is_factor):
        kind = "Years (X)" if is_factor else "Trait (Y)"
        win = tk.Toplevel(self); win.title(f"Add {kind}"); win.geometry("480x300")
        win.transient(self)
        ttk.Label(win, text=f"{kind} name:").pack(anchor="w", padx=8, pady=(8, 0))
        e_name = ttk.Entry(win); e_name.pack(fill="x", padx=8)
        ttk.Label(win, text="Values (comma or space separated, one per row):")\
            .pack(anchor="w", padx=8, pady=(8, 0))
        txt = tk.Text(win, height=8, font=("Consolas", 9))
        txt.pack(fill="both", expand=True, padx=8)
        if is_factor:
            e_name.insert(0, "Year"); txt.insert("1.0", "2019, 2020, 2021, 2022, 2023")
        else:
            e_name.insert(0, "Yield"); txt.insert("1.0", "2.1, 2.4, 2.5, 2.9, 3.2")
        def ok():
            name = e_name.get().strip()
            raw = txt.get("1.0", "end").replace("\n", ",")
            vals = [v.strip() for v in raw.replace(";", ",").split(",") if v.strip()]
            if not name or not vals:
                win.destroy()
                return
            if name in self.df.columns:
                win.destroy()
                messagebox.showwarning("Duplicate column", f"A column named '{name}' already exists.")
                return
            conv = []
            for v in vals:
                try: conv.append(float(v))
                except ValueError: conv.append(v)
            series = pd.Series(conv, name=name)
            self._clear_analysis_state()
            if self.df.empty:
                self.df = pd.DataFrame({name: series}).reset_index(drop=True)
            else:
                self.df = self.df.reset_index(drop=True)
                n = max(len(self.df), len(series))
                self.df = self.df.reindex(range(n))
                self.df.loc[:, name] = pd.Series(series.values)
            if is_factor and name not in self.years:
                self.years.append(name)
            if not is_factor and name not in self.traits:
                self.traits.append(name)
            if not self._source_name:
                self._source_name = "manually added columns"
            self.refresh_lists()
            self.update_preview()
            self.status.set(f"Added column '{name}'. Run the analysis again to update results/figures.")
        ttk.Button(win, text="Add", command=ok).pack(pady=6)

    def _clear_analysis_state(self):
        """Clear all analysis/export state so it cannot describe an older dataset."""
        self.results = []
        self.results_df = pd.DataFrame()
        self._n_selected_traits = 0
        self._individual_mode = False
        self.fig_configs = {}
        self.current_fig = None
        self._anns = []
        self._tag_anns = []
        self._drag_ann = None
        self._settings_snapshot = None
        self._last_run_settings = {}
        self.stale_var.set("")
        self.res_tree.delete(*self.res_tree.get_children())
        self.fig_combo.configure(values=[])
        self.fig_var.set("")
        self.sub_combo.configure(values=[])
        self.sub_var.set("")
        self.mpl_fig.clear()
        self.canvas.draw_idle()

    def set_data(self, df, msg):
        df = df.copy()
        df.columns = dedup_columns(df.columns)
        df = df.reset_index(drop=True)
        self.df = df
        self._clear_analysis_state()
        self.years = list(df.columns)
        self.traits  = list(df.columns)
        self.refresh_lists()
        self.update_preview()
        self.status.set(f"{msg} — {df.shape[0]} rows × {df.shape[1]} columns. "
                        "Select the YEARS column and the trait(s), then run the analysis.")

    def refresh_lists(self):
        for lb, items in ((self.fac_list, self.years), (self.tr_list, self.traits)):
            lb.delete(0, "end")
            for it in items:
                lb.insert("end", it)
        if hasattr(self, "rand_combo"):
            cols = ["None"] + [c for c in self.df.columns] if not self.df.empty else ["None"]
            self.rand_combo.configure(values=cols)

    def update_preview(self):
        self.preview.delete(*self.preview.get_children())
        if self.df.empty:
            self.preview.configure(columns=())
            return
        cols = list(self.df.columns)
        self.preview.configure(columns=cols)
        for c in cols:
            self.preview.heading(c, text=c)
            self.preview.column(c, width=95, anchor="center", stretch=False)
        for idx, r in enumerate(self.df.itertuples(index=False)):
            self.preview.insert("", "end", iid=str(idx),
                                values=["" if pd.isna(v) else str(v) for v in r])

    def delete_rows(self):
        sel = self.preview.selection()
        if not sel:
            return
        if not messagebox.askyesno("Delete rows", f"Delete {len(sel)} selected row(s)?"):
            return
        drop_idx = [int(i) for i in sel]
        keep = [i for i in range(len(self.df)) if i not in set(drop_idx)]
        self.df = self.df.iloc[keep].reset_index(drop=True)
        self._clear_analysis_state()
        self.update_preview()
        self.status.set(f"Deleted {len(drop_idx)} row(s). Run the analysis again to update results/figures.")

    # ==================================================================
    # ANALYSIS
    # ==================================================================
    def _selections(self):
        fac_sel = self.fac_list.curselection()
        years = self.years[fac_sel[0]] if fac_sel else None
        trs = [self.traits[i] for i in self.tr_list.curselection()]
        return years, list(dict.fromkeys(trs))

    def _sync_results_df(self):
        """Refresh the export table from the current in-memory results."""
        internal = ("x", "y", "yhat", "ysd", "yse", "y_is_means")
        disp = [{kk: vv for kk, vv in r.items() if kk not in internal}
                for r in self.results]
        self.results_df = pd.DataFrame(disp)

    def _refresh_results_tree(self):
        """Centralized refresh of the results table."""
        self.res_tree.heading("Levels", text=("n obs*" if self._individual_mode else "Levels"))
        self.res_tree.delete(*self.res_tree.get_children())
        for r in self.results:
            self.res_tree.insert("", "end", values=self._res_values(r))

    def run_analysis(self):
        # v1.5.5: every FAILED attempt clears previous results first, so no
        # stale table can survive an invalid run. User CANCELLATION (the
        # exploratory-mode dialog) preserves the previous results on purpose.
        years, trs = self._selections()
        if self.df.empty:
            self._clear_analysis_state()
            messagebox.showwarning("No data", "Load, paste or add data first.")
            return
        trs = [t for t in trs if t != years]   # the years column itself cannot be a trait
        if years is None or not trs:
            self._clear_analysis_state()
            messagebox.showwarning("Selection needed",
                                   "Select ONE YEARS column and at least one TRAIT "
                                   "(the YEARS column itself cannot be a trait).")
            return
        h2 = validate_heritability(self.h2_var.get())
        if h2 is None:
            self._clear_analysis_state()
            messagebox.showerror(
                "Heritability h² required",
                "Enter a valid heritability h² between 0 and 1 before running.\n\n"
                "GA = k × h² × SDp is biologically meaningless without an appropriate,\n"
                "trait-specific heritability. The h² entry starts blank on purpose.")
            return
        try:
            k = K_VALUES[self.k_var.get()]
        except KeyError:
            self._clear_analysis_state()
            messagebox.showerror("Invalid selection intensity", "Choose a selection intensity.")
            return

        rand = self.rand_var.get()
        rand = None if rand in ("", "None") else rand
        mixed = rand is not None
        if mixed and rand == years:
            self._clear_analysis_state()
            messagebox.showerror("Invalid random effect",
                                 "The random-effect (block/replicate) column must be\n"
                                 "different from the YEARS column.")
            return
        if mixed:
            try:
                import statsmodels.api  # noqa: F401
            except ImportError:
                self._clear_analysis_state()
                messagebox.showerror("statsmodels required",
                                     "Mixed-model analysis needs the 'statsmodels' package.\n"
                                     "Install it with:  pip install statsmodels")
                return

        individual = self.y_mode_var.get().startswith("Individual")
        if individual and not mixed:
            if not messagebox.askyesno(
                    "Individual-values mode is EXPLORATORY",
                    "Individual-values mode uses ALL observations and assumes they are\n"
                    "independent. With replicates/blocks inside years this causes\n"
                    "PSEUDOREPLICATION: p-values, R² and stars are optimistic and only\n"
                    "exploratory. Use 'Yearly means' for replicated experiments.\n\n"
                    "Continue with the exploratory analysis?"):
                return   # cancelled: keep previous results

        # passed all gates: old results are now invalid, wipe them
        self._clear_analysis_state()

        # Validate the X variable once, separately from trait conversion.
        raw_years = self.df[years]
        years_num_all = pd.to_numeric(raw_years, errors="coerce")
        if years_num_all.notna().sum() < 2:
            if raw_years.notna().sum() >= 2:
                messagebox.showerror(
                    "Invalid years column",
                    f"The YEARS column '{years}' contains fewer than 2 numeric values.\n"
                    "Please use numeric years (e.g., 2019, 2020).")
            else:
                messagebox.showwarning("No years", "The YEARS column has fewer than 2 complete values.")
            return

        rows, skipped = [], []
        notes_mixed = []
        self._individual_mode = individual
        if mixed:
            mode_label = f"Mixed model (random intercept: {rand})"
        else:
            mode_label = ("Individual values (EXPLORATORY)" if individual
                          else "Yearly means")
        for t in trs:
            trait_num = pd.to_numeric(self.df[t], errors="coerce")
            d = pd.DataFrame({"__year": years_num_all, "__trait": trait_num})
            d = d.replace([np.inf, -np.inf], np.nan).dropna()
            if d.empty:
                skipped.append((t, "no complete numeric observations"))
                continue
            try:
                if mixed:
                    grp_raw = self.df.loc[d.index, rand]
                    mm = mixed_model_stats(d["__year"].to_numpy(dtype=float),
                                           d["__trait"].to_numpy(dtype=float),
                                           grp_raw.to_numpy())
                    if mm is None:
                        skipped.append((t, "mixed model not fittable "
                                             "(need >= 2 groups and >= 4 observations, "
                                             "and statsmodels installed)"))
                        continue
                    # figure shows yearly means; inference comes from the mixed fit
                    grp = d.groupby("__year")["__trait"].agg(["mean", "std", "count"])
                    x = grp.index.to_numpy(dtype=float)
                    y = grp["mean"].to_numpy(dtype=float)
                    st = dict(slope=mm["slope"], intercept=np.nan, R2=np.nan,
                              pvalue=mm["pvalue"], slope_se=mm["slope_se"],
                              ci_low=mm["ci_low"], ci_high=mm["ci_high"])
                    st["intercept"] = float(np.mean(y) - mm["slope"] * np.mean(x))
                    st["yhat"] = st["intercept"] + mm["slope"] * x
                    sd_lvl = se_lvl = None
                    low_n = False
                    y_is_means = True
                    if not mm["converged"]:
                        notes_mixed.append(f"{t}: mixed model did not fully converge - "
                                           "treat its inference as approximate")
                elif individual:
                    if d["__year"].nunique() < 2:
                        skipped.append((t, "degenerate X: fewer than 2 distinct year values"))
                        continue
                    x = d["__year"].to_numpy(dtype=float)
                    y = d["__trait"].to_numpy(dtype=float)
                    sd_lvl = se_lvl = None       # error bars only make sense for means
                    low_n = False
                    y_is_means = False
                else:
                    grp = d.groupby("__year")["__trait"].agg(["mean", "std", "count"])
                    x = grp.index.to_numpy(dtype=float)
                    y = grp["mean"].to_numpy(dtype=float)
                    # Keep NaN for singleton levels: SD/SE are undefined, not zero.
                    sd_lvl = grp["std"].to_numpy(dtype=float)
                    se_lvl = (grp["std"] / np.sqrt(grp["count"])).to_numpy(dtype=float)
                    low_n = bool((grp["count"] < 2).any())
                    y_is_means = True
            except Exception as ex:
                skipped.append((t, str(ex)))
                continue
            if len(x) < 2:
                skipped.append((t, "fewer than 2 numeric year levels"))
                continue

            if not mixed:
                st = regression_stats(x, y)
            mean, sdp = mean_sd(d["__trait"].to_numpy(dtype=float))
            gam = genetic_advance_metrics(st["slope"], mean, sdp, k, h2)
            rows.append(dict(
                Factor=years, Trait=t, Levels=len(x), Intercept=st["intercept"],
                Slope=st["slope"], SlopeSE=st["slope_se"], CI_Low=st["ci_low"],
                CI_High=st["ci_high"], low_n=low_n, R2=st["R2"],
                pvalue=st["pvalue"], Sig="",
                Trend=trend_label(st["slope"], mean),
                Mean=mean, SD=sdp, k=k, h2=h2,
                AnnualGain=gam["AnnualGain"], AnnualGainPct=gam["AnnualGainPct"],
                GA=gam["GA"], GA_percent=gam["GAPct"], Mode=mode_label,
                y_is_means=y_is_means,
                x=x, y=y, yhat=st["yhat"], ysd=sd_lvl, yse=se_lvl))

        # Error bars need means mode AND every year level to have >= 2 observations.
        low_n_any = (not individual) and any(r.get("low_n") for r in rows)
        if individual or mixed or low_n_any:
            self.err_combo.configure(state="disabled")
            self.err_var2.set("None")
        else:
            self.err_combo.configure(state="readonly")

        if not rows:
            details = ""
            if skipped:
                details = "\n\nSkipped traits:\n" + "\n".join(
                    f"• {t}: {e}" for t, e in skipped)
            messagebox.showwarning(
                "No result",
                "No regression could be computed. Possible causes:\n"
                "  • The YEARS column has fewer than 2 numeric levels\n"
                "  • The selected trait(s) are not numeric or are all empty\n"
                "  • No rows remain after removing missing values" + details)
            return

        # Bonferroni uses the number actually selected, matching the interface text.
        self._n_selected_traits = len(trs)
        m = max(1, len(trs))
        use_b = self.var_mult.get()
        for r in rows:
            r["Sig"] = sig_stars(r["pvalue"], use_b, m) if pd.notna(r["pvalue"]) else ""
        self.results = rows
        self._sync_results_df()
        self._refresh_results_tree()

        # Snapshot the settings that define this analysis (staleness guard).
        self._settings_snapshot = snapshot_settings(
            self.y_mode_var.get(), k, h2, years, trs, random=rand)
        self.stale_var.set("")
        self._last_run_settings = dict(
            source=self._source_name or "—", years=years,
            y_mode=self.y_mode_var.get(), k=k, h2_global=h2,
            traits=list(trs), bonferroni=use_b, n_traits=len(trs),
            random=rand or "None")

        notes = []
        if skipped:
            notes.append(f"{len(skipped)} trait(s) SKIPPED: " +
                         "; ".join(f"{t} ({e})" for t, e in skipped))
        if low_n_any:
            notes.append("some year level(s) have a single observation - "
                         "SD/SE error bars disabled (undefined for n=1)")
        if individual:
            notes.append("INDIVIDUAL-VALUES MODE: EXPLORATORY inference only — "
                         "p-values/stars assume independence and can be optimistic "
                         "(pseudoreplication); use Yearly means for inference")
        if notes_mixed:
            notes.extend(notes_mixed)
        if notes:
            messagebox.showwarning("Analysis notes", "\n".join(notes))
        self._build_figure_configs()
        note_txt = (" | " + " | ".join(notes)) if notes else ""
        self.status.set(f"Analysis done: {len(rows)} regression(s) on '{years}'{note_txt}. "
                        "Switch to TAB 2 to view, style and export figures.")

    def _select_all_preview(self, e):
        self.preview.selection_set(self.preview.get_children())
        return "break"

    @staticmethod
    def _res_values(r):
        ci = "—"
        if pd.notna(r["CI_Low"]) and pd.notna(r["CI_High"]):
            ci = f"{r['CI_Low']:.4g} to {r['CI_High']:.4g}"
        return (r["Factor"], r["Trait"], r["Levels"], fmt_num(r["Slope"], 4),
                fmt_num(r["SlopeSE"], 4), ci, fmt_num(r["Intercept"], 4),
                fmt_num(r["R2"], 4), fmt_num(r["pvalue"], 4), r["Sig"], r["Trend"],
                fmt_num(r["Mean"], 4), fmt_num(r["SD"], 4), f"{r['k']:.2f}",
                fmt_num(r["h2"], 2), fmt_num(r["AnnualGain"], 4),
                fmt_num(r["AnnualGainPct"], 2), fmt_num(r["GA"], 4),
                fmt_num(r["GA_percent"], 2))

    # ---------------- per-trait heritability editing (Priority 1) ----------------
    def _edit_h2_cell(self, event):
        """Double-click on the h² column -> set a trait-specific heritability."""
        if not self.results:
            return
        col_id = self.res_tree.identify_column(event.x)
        try:
            col_name = self.res_tree["columns"][int(col_id.lstrip("#")) - 1]
        except (ValueError, IndexError):
            return
        if col_name != "h²":
            return
        iid = self.res_tree.identify_row(event.y)
        if not iid:
            return
        try:
            r = self.results[self.res_tree.index(iid)]
        except (ValueError, IndexError, tk.TclError):
            return
        ans = simpledialog.askstring(
            "Trait-specific heritability",
            f"Heritability h² for trait '{r['Trait']}' (0–1).\n"
            f"GA and GA % are recomputed immediately with this value.",
            initialvalue=fmt_num(r["h2"], 4),
            parent=self)
        if ans is None:
            return
        v = validate_heritability(ans)
        if v is None:
            messagebox.showerror("Invalid h²",
                                 "h² must be a number between 0 and 1.")
            return
        r["h2"] = v
        gam = genetic_advance_metrics(r["Slope"], r["Mean"], r["SD"], r["k"], v)
        r["AnnualGain"], r["AnnualGainPct"] = gam["AnnualGain"], gam["AnnualGainPct"]
        r["GA"], r["GA_percent"] = gam["GA"], gam["GAPct"]
        self._sync_results_df()
        self._refresh_results_tree()
        # re-evaluate staleness instead of wiping the flag: the h² row was
        # recomputed consistently, but OTHER settings may still differ from
        # the run snapshot (e.g. the user changed Y mode before this edit).
        self._on_setting_changed()
        self.status.set(f"h²({r['Trait']}) = {v:.4g} — GA recomputed. "
                        "Figure stats boxes update on the next figure refresh.")

    def on_mult_toggle(self):
        """Recompute significance stars in place when Bonferroni is toggled."""
        if not self.results:
            return
        m = max(1, self._n_selected_traits or len(self.results))
        use = self.var_mult.get()
        for r in self.results:
            r["Sig"] = sig_stars(r["pvalue"], use, m) if pd.notna(r["pvalue"]) else ""
        self._last_run_settings["bonferroni"] = use
        self._sync_results_df()
        self._refresh_results_tree()
        if self.fig_configs:
            self.update_figure()

    # ==================================================================
    # RESIDUAL DIAGNOSTICS + NONLINEARITY (Priority 3)
    # ==================================================================
    def open_diagnostics(self):
        if not self.results:
            messagebox.showwarning("No results", "Run the analysis first.")
            return
        win = tk.Toplevel(self)
        win.title("Residual diagnostics & linearity check")
        win.geometry("820x640")
        topf = ttk.Frame(win, padding=6); topf.pack(fill="x")
        ttk.Label(topf, text="Trait:").pack(side="left")
        dvar = tk.StringVar(value=self.results[0]["Trait"])
        dcombo = ttk.Combobox(topf, textvariable=dvar, state="readonly",
                              values=[r["Trait"] for r in self.results])
        dcombo.pack(side="left", padx=6)

        fig = Figure(figsize=(7.4, 4.2), tight_layout=True)
        cv = FigureCanvasTkAgg(fig, master=win)
        cv.get_tk_widget().pack(fill="both", expand=True, padx=6)
        summary = tk.Text(win, height=8, wrap="word", font=("Consolas", 9))
        summary.pack(fill="x", padx=6, pady=6)
        # release the figure's renderer/memory when the window closes
        win.bind("<Destroy>", lambda e: fig.clf())

        def refresh(*_a):
            row = next((r for r in self.results if r["Trait"] == dvar.get()),
                       self.results[0])
            st = residual_stats(row["x"], row["y"])
            cur = quadratic_curvature(row["x"], row["y"])
            fig.clear()
            ax1 = fig.add_subplot(1, 2, 1)
            ax1.axhline(0.0, color="gray", lw=0.8)
            ax1.scatter(st["fitted"], st["residuals"], color="#1f77b4",
                        edgecolor="black", linewidth=0.5)
            ax1.set_xlabel("Fitted values"); ax1.set_ylabel("Residuals")
            ax1.set_title("Residuals vs fitted", fontsize=10)
            ax1.grid(True, linestyle=":", alpha=0.5)
            ax2 = fig.add_subplot(1, 2, 2)
            ax2.axhline(0.0, color="gray", lw=0.8)
            ax2.plot(st["x"], st["residuals"], "o-", color="#d62728",
                     markeredgecolor="black", markeredgewidth=0.5)
            ax2.set_xlabel(row["Factor"]); ax2.set_ylabel("Residuals")
            ax2.set_title("Residuals vs year", fontsize=10)
            ax2.grid(True, linestyle=":", alpha=0.5)
            cv.draw_idle()

            lines = [f"Trait: {row['Trait']}   mode: {row['Mode']}   "
                     f"n year levels: {row['Levels']}"]
            if str(row["Mode"]).startswith("Mixed"):
                lines.append("NOTE: diagnostics below are OLS on the yearly means "
                             "(BLUP-based mixed residuals are not computed); the "
                             "slope/SE/p in the results table come from the mixed fit.")
            if len(st["residuals"]) >= 4:
                lines.append(
                    f"Normality (Jarque-Bera style): stat = {st['jb_stat']:.3f}, "
                    f"p = {st['jb_p']:.4f}  ->  "
                    + ("residuals may depart from normality (small p)"
                       if st["jb_p"] < 0.05 else
                       "no strong evidence against normality"))
                if st["outliers"]:
                    yrs = ", ".join(f"{st['x'][i]:g} (z={st['std_resid'][i]:+.2f})"
                                    for i in st["outliers"])
                    lines.append(f"Potential outlier year(s): {yrs}")
                else:
                    lines.append("No outlier years (|studentized residual| "
                                 f"> {OUTLIER_Z:g}).")
            else:
                lines.append("Normality/outlier diagnostics need >= 4 year levels.")
            if np.isfinite(cur["p"]):
                lines.append(
                    f"Curvature check (linear vs quadratic F-test): "
                    f"F = {cur['f']:.3f}, p = {cur['p']:.4f}  ->  "
                    + ("WARNING: significant curvature — a linear year trend may be "
                       "inadequate; consider a quadratic/nonlinear model."
                       if cur["p"] < 0.05 else
                       "no significant curvature detected; linear trend adequate."))
            else:
                lines.append("Curvature check needs >= 4 year levels.")
            lines.append("")
            lines.append("Replicated designs (blocks/reps/locations within years) "
                         "need mixed models for valid inference; the Individual-values "
                         "mode here remains exploratory.")
            summary.delete("1.0", "end")
            summary.insert("1.0", "\n".join(lines))

        dcombo.bind("<<ComboboxSelected>>", refresh)
        refresh()

    # ==================================================================
    # EXPORT
    # ==================================================================
    def export_results(self):
        if self.results_df.empty:
            messagebox.showwarning("No results", "Run the analysis first.")
            return
        if not self._warn_if_stale():
            return
        path = filedialog.asksaveasfilename(defaultextension=".xlsx",
                                            filetypes=[("Excel", "*.xlsx"), ("CSV", "*.csv")])
        if not path:
            return
        try:
            out = friendly_export_frame(self.results_df)
            if path.lower().endswith(".csv"):
                out.to_csv(path, index=False)
            else:
                out.to_excel(path, index=False, sheet_name="GA_results")
            self.status.set(f"Results saved: {path}")
        except Exception as e:
            messagebox.showerror("Export error", str(e))

    # ==================================================================
    # FIGURES
    # ==================================================================
    def _build_figure_configs(self):
        self.fig_configs = {}
        rows = self.results
        if not rows:
            return
        f = rows[0]["Factor"]
        cfg = dict(factor=f, title=f"Regression of {f} vs. traits", xlabel=f,
                   tag_style="letters", width=8.0,
                   height=max(4.0, 2.8 * int(np.ceil(len(rows) / 2))),
                   dpi=300, ncols=min(2, len(rows)), fontsize=11, pointsize=6,
                   grid=True, legend=True, box=True, box_pos=BOX_PRESETS["Top left"],
                   err="None", subs={})
        for r in rows:
            cfg["subs"][r["Trait"]] = dict(
                ylabel=r["Trait"], color="#1f77b4", linestyle="-", marker="o",
                box_pos=BOX_PRESETS["Top left"],
                tag_pos=(0.03, 0.03, "left", "bottom"))
        self.fig_configs[f] = cfg
        self.fig_combo.configure(values=list(self.fig_configs))
        self.fig_var.set(f)
        self.current_fig = f
        self._load_cfg_to_controls(cfg)
        self.nb.select(1)
        self.update_figure()

    def _load_cfg_to_controls(self, cfg=None):
        if cfg is None:
            cfg = self.fig_configs.get(self.current_fig)
        if not cfg:
            return
        self.e_title.delete(0, "end"); self.e_title.insert(0, cfg["title"])
        self.e_x.delete(0, "end");     self.e_x.insert(0, cfg["xlabel"])
        tagmap = {"letters": "Letters (a)", "numbers": "Numbers (1)", "none": "None"}
        self.tag_var.set(tagmap.get(cfg["tag_style"], "Letters (a)"))
        self.e_w.delete(0, "end");  self.e_w.insert(0, str(cfg["width"]))
        self.e_h.delete(0, "end");  self.e_h.insert(0, str(cfg["height"]))
        self.e_cols.delete(0, "end"); self.e_cols.insert(0, str(cfg["ncols"]))
        self.e_dpi.delete(0, "end");  self.e_dpi.insert(0, str(cfg["dpi"]))
        self.e_fs.delete(0, "end");   self.e_fs.insert(0, str(cfg["fontsize"]))
        self.e_ps.delete(0, "end");   self.e_ps.insert(0, str(cfg["pointsize"]))
        self.var_grid.set(cfg["grid"]); self.var_leg.set(cfg["legend"])
        self.var_box.set(cfg["box"])
        self.err_var2.set(cfg["err"])
        poses = [tuple(s.get("box_pos", cfg["box_pos"])) for s in cfg["subs"].values()]
        preset = next((name for name, v in BOX_PRESETS.items()
                       if all(tuple(p) == tuple(v) for p in poses)), None)
        self.boxpos_var.set(preset if preset else "Custom (drag with mouse)")
        self.sub_combo.configure(values=list(cfg["subs"]))
        if cfg["subs"]:
            t0 = list(cfg["subs"])[0]
            self.sub_var.set(t0)
            self._load_sub_to_controls(cfg["subs"][t0])

    def _load_sub_to_controls(self, sub):
        self.e_y.delete(0, "end"); self.e_y.insert(0, sub["ylabel"])
        self.line_var.set({v: k for k, v in LINE_STYLES.items()}.get(sub["linestyle"], "Solid"))
        self.mark_var.set({v: k for k, v in MARK_STYLES.items()}.get(sub["marker"], "Circle"))
        self.color_btn.configure(bg=sub["color"], activebackground=sub["color"])

    def on_fig_change(self):
        self.current_fig = self.fig_var.get()
        cfg = self.fig_configs.get(self.current_fig)
        if cfg:
            self._load_cfg_to_controls(cfg)
            self.update_figure()

    def on_sub_change(self):
        cfg = self.fig_configs.get(self.current_fig)
        if cfg and self.sub_var.get() in cfg["subs"]:
            self._load_sub_to_controls(cfg["subs"][self.sub_var.get()])

    def reset_positions(self):
        cfg = self.fig_configs.get(self.current_fig)
        if not cfg:
            return
        cfg["box_pos"] = BOX_PRESETS["Top left"]
        for s in cfg["subs"].values():
            s["box_pos"] = BOX_PRESETS["Top left"]
            s["tag_pos"] = (0.03, 0.03, "left", "bottom")
        self._load_cfg_to_controls(cfg)
        self.update_figure()
        self.status.set("Stats-box and panel-tag positions reset for all panels.")

    def on_box_preset(self):
        cfg = self.fig_configs.get(self.current_fig)
        if not cfg:
            return
        name = self.boxpos_var.get()
        if name in BOX_PRESETS:
            cfg["box_pos"] = BOX_PRESETS[name]
            for s in cfg["subs"].values():
                s["box_pos"] = BOX_PRESETS[name]
            self.update_figure()
        else:
            self.status.set("Custom position kept — drag the box with the mouse or pick a preset.")

    def pick_color(self):
        c = colorchooser.askcolor()[1]
        if c:
            self.color_btn.configure(bg=c, activebackground=c)

    def apply_sub_style(self):
        cfg = self.fig_configs.get(self.current_fig)
        t = self.sub_var.get()
        if not cfg or t not in cfg["subs"]:
            return
        cfg["subs"][t].update(
            ylabel=self.e_y.get().strip() or t,
            color=self.color_btn.cget("bg"),
            linestyle=LINE_STYLES[self.line_var.get()],
            marker=MARK_STYLES[self.mark_var.get()])
        self.update_figure()

    # ---------------- stats box dragging ----------------
    def _box_press(self, event):
        if event.inaxes is None:
            return
        if getattr(self, "toolbar", None) is not None and getattr(self.toolbar, "mode", ""):
            return  # toolbar zoom/pan mode active: let it own the mouse
        for kind, items in (("box", self._anns), ("tag", self._tag_anns)):
            for ax, ann, trait in items:
                if ax is event.inaxes and ann.get_visible():
                    try:
                        if ann.get_window_extent().contains(event.x, event.y):
                            self._drag_ann, self._drag_ax = ann, ax
                            self._drag_trait, self._drag_kind = trait, kind
                            return
                    except Exception:
                        pass

    def _box_drag(self, event):
        if self._drag_ann is None or event.inaxes is not self._drag_ax:
            return
        cfg = self.fig_configs.get(self.current_fig)
        if not cfg or self._drag_trait not in cfg["subs"]:
            return
        sub = cfg["subs"][self._drag_trait]
        try:
            fx, fy = self._drag_ax.transAxes.inverted().transform((event.x, event.y))
        except Exception:
            return
        fx, fy = float(np.clip(fx, 0.02, 0.98)), float(np.clip(fy, 0.02, 0.98))
        ha = "left" if fx < 0.5 else "right"
        va = "bottom" if fy < 0.5 else "top"
        if self._drag_kind == "tag":
            sub["tag_pos"] = (fx, fy, ha, va)
        else:
            sub["box_pos"] = (fx, fy, ha, va)
            self.boxpos_var.set("Custom (drag with mouse)")
        self._drag_ann.set_position((fx, fy))
        self._drag_ann.set_horizontalalignment(ha)
        self._drag_ann.set_verticalalignment(va)
        self.canvas.draw_idle()

    def _box_release(self, event):
        was_dragging = self._drag_ann is not None
        self._drag_ann = None
        self._drag_ax = None
        if was_dragging and self.fig_configs.get(self.current_fig):
            self.update_figure()   # legend relocates if box now sits bottom-right

    # ---------------- figure drawing ----------------
    def update_figure(self):
        """Redraw the figure. Returns True on success, False when controls are invalid."""
        cfg = self.fig_configs.get(self.current_fig)
        if not cfg:
            self.mpl_fig.clear()
            self.canvas.draw_idle()
            return False
        # v1.5.5: validate ALL numeric figure controls; complain instead of
        # silently keeping old values.
        errors = validate_figure_controls(self.e_w.get(), self.e_h.get(),
                                          self.e_cols.get(), self.e_dpi.get(),
                                          self.e_fs.get(), self.e_ps.get())
        if errors:
            messagebox.showerror(
                "Invalid figure settings",
                "Please fix the figure controls:\n\n• " + "\n• ".join(errors))
            return False
        cfg["title"]  = self.e_title.get().strip() or cfg["title"]
        cfg["xlabel"] = self.e_x.get().strip()    or cfg["xlabel"]
        ts = self.tag_var.get()
        cfg["tag_style"] = "letters" if ts.startswith("Letters") else ("numbers" if ts.startswith("Numbers") else "none")
        for key, entry, cast in (("width", self.e_w, float), ("height", self.e_h, float),
                                 ("ncols", self.e_cols, int), ("dpi", self.e_dpi, int),
                                 ("fontsize", self.e_fs, _int_from_entry),
                                 ("pointsize", self.e_ps, _int_from_entry)):
            cfg[key] = cast(entry.get())
        cfg["grid"] = self.var_grid.get(); cfg["legend"] = self.var_leg.get()
        cfg["box"] = self.var_box.get();   cfg["err"] = self.err_var2.get()

        rows = [r for r in self.results if r["Factor"] == cfg["factor"]]
        n = len(rows)
        ncols = max(1, min(cfg["ncols"], n))
        nrows = int(np.ceil(n / ncols))

        self.mpl_fig.clear()
        self.mpl_fig.set_size_inches(cfg["width"], cfg["height"])
        try:
            self.mpl_fig.suptitle(cfg["title"], fontsize=cfg["fontsize"] + 3, fontweight="bold")
        except Exception:
            pass
        self._anns = []
        self._tag_anns = []
        for i, r in enumerate(rows):
            ax = self.mpl_fig.add_subplot(nrows, ncols, i + 1)
            sub = cfg["subs"][r["Trait"]]
            bx, by, bha, bva = sub.get("box_pos", cfg["box_pos"])
            tx, ty, tha, tva = sub.get("tag_pos", (0.03, 0.03, "left", "bottom"))
            x, y = r["x"], r["y"]

            if cfg["err"] == "SD" and r.get("ysd") is not None:
                ax.errorbar(x, y, yerr=r["ysd"], fmt="none", ecolor=sub["color"],
                            elinewidth=1.3, capsize=3, alpha=0.75, zorder=2)
            elif cfg["err"] == "SE" and r.get("yse") is not None:
                ax.errorbar(x, y, yerr=r["yse"], fmt="none", ecolor=sub["color"],
                            elinewidth=1.3, capsize=3, alpha=0.75, zorder=2)

            if sub["marker"]:   # marker "" (None) -> line-only panel, no point symbols
                ax.scatter(x, y, s=cfg["pointsize"] ** 2 * 4, color=sub["color"],
                           marker=sub["marker"], edgecolor="black", linewidth=0.5,
                           zorder=3, label=("Observed mean"
                                            if r.get("y_is_means", True)
                                            else "Observed values"))
            xs = np.linspace(x.min(), x.max(), 200)
            ax.plot(xs, r["Intercept"] + r["Slope"] * xs, color=sub["color"],
                    linestyle=sub["linestyle"], linewidth=1.8,
                    label=equation_text(r["Intercept"], r["Slope"], 3), zorder=2)
            if cfg["grid"]:
                ax.grid(True, linestyle=":", alpha=0.5)
            ax.set_xlabel(cfg["xlabel"], fontsize=cfg["fontsize"])
            ax.set_ylabel(sub["ylabel"], fontsize=cfg["fontsize"])
            ax.tick_params(labelsize=cfg["fontsize"] - 2)

            texts = []
            if self.var_eq.get():
                texts.append(equation_text(r["Intercept"], r["Slope"], 4))
            if self.var_r2.get():
                r2_txt = f"R$^2$ = {r['R2']:.4f}" if pd.notna(r['R2']) else "R$^2$ = —"
                if r['Sig']:
                    r2_txt += f"$^{{{r['Sig']}}}$"
                texts.append(r2_txt)
            if cfg["box"] and texts:
                ann = ax.text(bx, by, "\n".join(texts), transform=ax.transAxes,
                              fontsize=cfg["fontsize"] - 2, va=bva, ha=bha,
                              bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="gray", alpha=0.85))
                self._anns.append((ax, ann, r["Trait"]))

            if cfg["tag_style"] != "none":
                tag = f"({chr(97 + i)})" if cfg["tag_style"] == "letters" else f"({i + 1})"
                ann_t = ax.text(tx, ty, tag, transform=ax.transAxes,
                                fontsize=cfg["fontsize"] + 2,
                                fontweight="bold", va=tva, ha=tha)
                self._tag_anns.append((ax, ann_t, r["Trait"]))
            if cfg["legend"]:
                box_br = (cfg["box"] and bha == "right" and bva == "bottom")
                ax.legend(fontsize=cfg["fontsize"] - 3, frameon=True,
                          loc="upper left" if box_br else "lower right")
        self.mpl_fig.tight_layout(rect=(0, 0, 1, 0.96))
        self.canvas.draw_idle()
        self.status.set(f"Figure updated: {cfg['factor']} — {n} panel(s). "
                        "Drag each stats box and each (a)/(1) tag independently.")
        return True

    def save_image(self):
        cfg = self.fig_configs.get(self.current_fig)
        if not cfg:
            messagebox.showwarning("No figure", "Run the analysis first.")
            return
        # v1.5.5: apply current figure controls BEFORE saving so unsaved
        # title/size/style edits are never lost.
        if not self.update_figure():
            return
        path = filedialog.asksaveasfilename(
            defaultextension=".png",
            initialfile=f"GA_regression_{cfg['factor']}",
            filetypes=[("PNG", "*.png"), ("JPEG", "*.jpg"),
                       ("PDF", "*.pdf"), ("TIFF", "*.tif")])
        if not path:
            return
        try:
            self.mpl_fig.savefig(path, dpi=cfg["dpi"], bbox_inches="tight")
            self.status.set(f"Figure saved: {path}")
        except Exception as e:
            messagebox.showerror("Save error", str(e))

    def save_excel(self):
        if not self.results:
            messagebox.showwarning("No data", "Run the analysis first.")
            return
        if not self._warn_if_stale():
            return
        path = filedialog.asksaveasfilename(defaultextension=".xlsx",
                                            initialfile="Genetic_Advance_Analysis",
                                            filetypes=[("Excel", "*.xlsx")])
        if not path:
            return
        try:
            with pd.ExcelWriter(path, engine="openpyxl") as w:
                friendly_export_frame(self.results_df).to_excel(
                    w, sheet_name="GA_summary", index=False)
                self._settings_sheet().to_excel(w, sheet_name="Analysis_settings",
                                                index=False)
                used = {"GA_summary", "Analysis_settings"}
                for r in self.results:
                    base = safe_sheet(f"{r['Factor']}_{r['Trait']}")
                    sheet, n = base, 2
                    while sheet in used:
                        suf = f"_{n}"
                        sheet = base[:31 - len(suf)] + suf
                        n += 1
                    used.add(sheet)
                    tcol = r["Trait"][:25]      # keep Excel headers readable
                    data = {r["Factor"]: r["x"],
                            (f"{tcol}_mean" if r.get("y_is_means", True)
                             else tcol): r["y"]}
                    if r.get("ysd") is not None:
                        data["SD"] = r["ysd"]
                        data["SE"] = r["yse"]
                    data["Fitted_y"] = r["yhat"]
                    out = pd.DataFrame(data)
                    out.to_excel(w, sheet_name=sheet, index=False)
            self.status.set(f"Excel saved: {path}")
        except Exception as e:
            messagebox.showerror("Save error", str(e))

    def _settings_sheet(self):
        """Analysis-settings sheet for the Excel export (Priority 2)."""
        rows = settings_sheet_rows(
            APP_VERSION, datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            self._source_name, self._last_run_settings, self.results)
        return pd.DataFrame(rows, columns=["Setting", "Value"])


if __name__ == "__main__":
    app = GAApp()
    app.mainloop()

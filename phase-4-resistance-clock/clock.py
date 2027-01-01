"""
Resistance clock: per (country, pathogen, antibiotic) series.

Measure: NON-SUSCEPTIBLE (intermediate + resistant) = N_I_R / N.
Never called "resistant" anywhere in this module.

Fit: binomial GLM, logit link, year as predictor, weights = N.
Quasi-binomial dispersion: phi = max(1, Pearson chi-square / df); applied
only when > 1.  slope_per_year and slope_ci_* are on the logit scale
(logit-units per year); see README.md.

Statuses (per series × threshold):
  already_crossed  – pooled last-3 observed years >= threshold.
                     year = first observed year at/above threshold.
                     No projection.
  no_upward_trend  – slope 95% CI includes zero or is negative.
                     No projected year.
  projected        – upward trend, projected crossing <= last_year + 50.
  beyond_horizon   – upward trend, projected crossing > last_year + 50.
"""

import collections
import csv
import math
import os

DATA = os.path.join(os.path.dirname(__file__), "data", "raw", "summary_AMR_filtered.csv")
OUT  = os.path.join(os.path.dirname(__file__), "data", "clock.csv")

THRESHOLDS = [0.25, 0.50]
MIN_YEARS  = 8    # qualifying years (N >= MIN_N) needed to fit
MIN_N      = 30   # minimum isolates per year
HORIZON    = 50   # beyond_horizon if > HORIZON years ahead
Z95        = 1.959964  # 97.5th percentile of standard normal

FIELDNAMES = [
    "country", "pathogen", "antibiotic", "threshold",
    "n_years", "first_year", "last_year",
    "last_p_pooled",                      # % non-susceptible, pooled last 3 years
    "slope_per_year",                     # logit-scale slope
    "slope_ci_low", "slope_ci_high",      # 95% CI on logit-scale slope
    "status",
    "year",                               # see docstring for meaning per status
    "year_ci_low", "year_ci_high",        # 95% CI on crossing year (projected only)
                                          # clipped: lo >= last_year+1, hi <= last_year+100
    "ci_note",                            # "uninformative" if clipped span > 60 yr, else ""
]

_CI_SPAN_UNINFORMATIVE = 60   # yr; wider than this → ci_note = "uninformative"


# ── numerics ────────────────────────────────────────────────────────────────

def _sigmoid(x):
    x = max(-500.0, min(500.0, x))
    return 1.0 / (1.0 + math.exp(-x))


def logit(p):
    p = max(1e-9, min(1.0 - 1e-9, p))
    return math.log(p / (1.0 - p))


def fit_logit_glm(years, y, w, max_iter=200, tol=1e-10):
    """Weighted logistic regression: logit(mu) = a + b * year.

    Parameters
    ----------
    years : list[int|float]   predictor values (centered internally)
    y     : list[float]       observed fractions in [0, 1]
    w     : list[float]       binomial weights (N per year)

    Returns
    -------
    a, b : float              intercept and slope for ORIGINAL year scale
    cov_aa, cov_ab, cov_bb   quasi-covariance (scaled by phi)
    phi  : float              dispersion (>= 1)
    """
    n = len(years)
    if n < 3:
        raise ValueError("Need >= 3 points")

    # Center years for numerical stability
    xm = sum(years) / n
    x  = [yr - xm for yr in years]

    # Initial beta: intercept at logit(weighted mean y), slope = 0
    sw   = sum(w)
    mean_y = max(1e-9, min(1.0 - 1e-9, sum(yi * wi for yi, wi in zip(y, w)) / sw))
    beta = [logit(mean_y), 0.0]

    for _ in range(max_iter):
        eta = [beta[0] + beta[1] * xi for xi in x]
        mu  = [max(1e-9, min(1.0 - 1e-9, _sigmoid(e))) for e in eta]
        v   = [mi * (1.0 - mi) for mi in mu]
        W   = [wi * vi for wi, vi in zip(w, v)]
        z   = [ei + (yi - mi) / vi
               for ei, yi, mi, vi in zip(eta, y, mu, v)]

        A00 = sum(W)
        A01 = sum(Wi * xi for Wi, xi in zip(W, x))
        A11 = sum(Wi * xi * xi for Wi, xi in zip(W, x))
        b0  = sum(Wi * zi for Wi, zi in zip(W, z))
        b1  = sum(Wi * xi * zi for Wi, xi, zi in zip(W, x, z))

        det = A00 * A11 - A01 * A01
        if abs(det) < 1e-15:
            raise ValueError("Singular XtWX")

        new_beta = [(A11 * b0 - A01 * b1) / det,
                    (A00 * b1 - A01 * b0) / det]

        if abs(new_beta[0] - beta[0]) + abs(new_beta[1] - beta[1]) < tol:
            beta = new_beta
            break
        beta = new_beta

    # Recompute at final beta
    eta = [beta[0] + beta[1] * xi for xi in x]
    mu  = [max(1e-9, min(1.0 - 1e-9, _sigmoid(e))) for e in eta]
    v   = [mi * (1.0 - mi) for mi in mu]
    W   = [wi * vi for wi, vi in zip(w, v)]

    A00 = sum(W);  A01 = sum(Wi * xi for Wi, xi in zip(W, x))
    A11 = sum(Wi * xi * xi for Wi, xi in zip(W, x))
    det = A00 * A11 - A01 * A01

    # Unscaled (X^T W X)^{-1}
    V00 =  A11 / det
    V01 = -A01 / det
    V11 =  A00 / det

    # Pearson chi-square dispersion
    pearson = sum(wi * (yi - mi) ** 2 / vi
                  for wi, yi, mi, vi in zip(w, y, mu, v))
    df  = n - 2
    phi = max(1.0, pearson / df)

    # Transform intercept back to original year scale:
    #   a_orig = a_cent - b * x_mean
    b_coef = beta[1]
    a_coef = beta[0] - b_coef * xm

    # Covariance of (a_orig, b) via change-of-variables:
    #   a_orig = a_cent - b * xm  →  Jacobian J = [[1, -xm], [0, 1]]
    cov_aa = phi * (V00 + xm * xm * V11 - 2.0 * xm * V01)
    cov_ab = phi * (V01 - xm * V11)
    cov_bb = phi * V11

    return a_coef, b_coef, cov_aa, cov_ab, cov_bb, phi


def project_crossing(a, b, threshold, cov_aa, cov_ab, cov_bb):
    """Return (year_cross, ci_low, ci_high) via delta method.

    Returns (None, None, None) if b == 0 or crossing already passed.
    """
    if abs(b) < 1e-12:
        return None, None, None
    logit_T    = logit(threshold)
    year_cross = (logit_T - a) / b

    # Delta method: Var(year_cross)
    # g(a, b) = (logit_T - a) / b
    # dg/da = -1/b,  dg/db = -year_cross/b
    dg_da = -1.0 / b
    dg_db = -year_cross / b
    var_yc = (dg_da ** 2 * cov_aa
              + dg_db ** 2 * cov_bb
              + 2.0 * dg_da * dg_db * cov_ab)
    se_yc  = math.sqrt(max(0.0, var_yc))

    return year_cross, year_cross - Z95 * se_yc, year_cross + Z95 * se_yc


# ── status assignment ────────────────────────────────────────────────────────

def classify_series(pts, threshold, fit_result, last_year):
    """
    pts        : sorted list of (year, N_I_R, N)  [all have N >= MIN_N]
    threshold  : float (0.25 or 0.50)
    fit_result : (a, b, cov_aa, cov_ab, cov_bb, phi) or None
    last_year  : int

    Returns
    -------
    (status, year_val, yc_low, yc_high, last_p_pooled)
    where last_p_pooled is a fraction [0, 1].
    """
    # Pooled last-3 observed years
    last3      = pts[-3:]
    pool_nir   = sum(s[1] for s in last3)
    pool_n     = sum(s[2] for s in last3)
    last_p_pool = pool_nir / pool_n if pool_n else 0.0

    # 1. Already crossed?
    if last_p_pool >= threshold:
        first_cross = next(
            (yr for yr, nir, n in pts if nir / n >= threshold), None
        )
        return "already_crossed", first_cross, None, None, last_p_pool

    # 2. No fit → conservatively no_upward_trend
    if fit_result is None:
        return "no_upward_trend", None, None, None, last_p_pool

    a, b, cov_aa, cov_ab, cov_bb, phi = fit_result
    se_b          = math.sqrt(cov_bb)
    slope_ci_low  = b - Z95 * se_b

    # 3. No upward trend: CI of slope includes 0 or is negative
    if slope_ci_low <= 0.0:
        return "no_upward_trend", None, None, None, last_p_pool

    # 4. Project crossing
    yc, yc_lo, yc_hi = project_crossing(a, b, threshold, cov_aa, cov_ab, cov_bb)

    if yc is None or yc <= last_year:
        # model says already crossed but pooled last-3 doesn't: conservative
        return "no_upward_trend", None, None, None, last_p_pool

    if yc - last_year > HORIZON:
        status = "beyond_horizon"
    else:
        status = "projected"

    return status, round(yc), yc_lo, yc_hi, last_p_pool


# ── main loop ────────────────────────────────────────────────────────────────

def run_clock(rows, min_years=MIN_YEARS):
    series_map = collections.defaultdict(list)
    for r in rows:
        try:
            n   = int(r["N"])
            nir = int(r["N_I_R"])
        except ValueError:
            continue
        if n < MIN_N:
            continue
        series_map[(r["Country"], r["Pathogen"], r["Antibiotic"])].append(
            (int(r["Year"]), nir, n)
        )

    results = []
    for (country, pathogen, antibiotic), pts in sorted(series_map.items()):
        pts.sort()
        if len(pts) < min_years:
            continue

        years_     = [p[0] for p in pts]
        y_         = [p[1] / p[2] for p in pts]
        w_         = [float(p[2]) for p in pts]
        first_year = years_[0]
        last_year  = years_[-1]

        try:
            fit_result = fit_logit_glm(years_, y_, w_)
            a, b, cov_aa, cov_ab, cov_bb, phi = fit_result
            se_b          = math.sqrt(cov_bb)
            slope_ci_low  = round(b - Z95 * se_b, 6)
            slope_ci_high = round(b + Z95 * se_b, 6)
            b_out         = round(b, 6)
        except Exception:
            fit_result    = None
            b_out         = ""
            slope_ci_low  = ""
            slope_ci_high = ""

        for threshold in THRESHOLDS:
            status, year_val, yc_lo, yc_hi, last_p = classify_series(
                pts, threshold, fit_result, last_year
            )
            # Clip raw delta-method CI: lo >= last_year+1, hi <= last_year+100
            if yc_lo is not None and yc_hi is not None:
                ci_lo = max(round(yc_lo), last_year + 1)
                ci_hi = min(round(yc_hi), last_year + 100)
                ci_note = ("uninformative" if (ci_hi - ci_lo) > _CI_SPAN_UNINFORMATIVE
                           else "")
            else:
                ci_lo = ci_hi = ci_note = ""

            results.append({
                "country":        country,
                "pathogen":       pathogen,
                "antibiotic":     antibiotic,
                "threshold":      threshold,
                "n_years":        len(pts),
                "first_year":     first_year,
                "last_year":      last_year,
                "last_p_pooled":  round(last_p * 100, 2),   # percent
                "slope_per_year": b_out,
                "slope_ci_low":   slope_ci_low,
                "slope_ci_high":  slope_ci_high,
                "status":         status,
                "year":           year_val if year_val is not None else "",
                "year_ci_low":    ci_lo,
                "year_ci_high":   ci_hi,
                "ci_note":        ci_note,
            })

    return results


def main():
    with open(DATA, newline="") as f:
        rows = list(csv.DictReader(f))

    results = run_clock(rows)

    os.makedirs(os.path.join(os.path.dirname(__file__), "data"), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDNAMES)
        w.writeheader()
        w.writerows(results)

    print(f"Wrote {len(results)} rows → {OUT}")
    for threshold in THRESHOLDS:
        t_res  = [r for r in results if r["threshold"] == threshold]
        counts = collections.Counter(r["status"] for r in t_res)
        n_unin = sum(1 for r in t_res
                     if r["status"] == "projected" and r["ci_note"] == "uninformative")
        print(f"\nThreshold {int(threshold * 100)}% non-susceptible:")
        for status in ["already_crossed", "no_upward_trend", "projected", "beyond_horizon"]:
            print(f"  {status}: {counts.get(status, 0)}")
        print(f"  projected rows marked uninformative (raw CI span > "
              f"{_CI_SPAN_UNINFORMATIVE} yr): {n_unin}")
    return results


if __name__ == "__main__":
    main()

"""
Back-test: fit on data up to TRAIN_END, predict at PRED_YEAR.

For each (country, pathogen, antibiotic) series with at least MIN_TRAIN_YEARS
qualifying years (N >= MIN_N) up to TRAIN_END and an observed value in PRED_YEAR:

  - Fit logistic GLM on training data.
  - Compute 95% CI for the predicted mean non-susceptible fraction at PRED_YEAR
    (delta method on logit scale, transformed to probability scale).
    Note: this is a CI for the mean prediction, not a full predictive interval
    with binomial noise.  Coverage below 95% means the extrapolation uncertainty
    is not fully captured.
  - Compare with observed PRED_YEAR value.

For the 25% threshold: report how many series predicted to cross by PRED_YEAR
actually crossed by PRED_YEAR.
"""

import collections
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from clock import fit_logit_glm, logit, _sigmoid, Z95, MIN_N

DATA           = os.path.join(os.path.dirname(__file__), "data", "raw", "summary_AMR_filtered.csv")
TRAIN_END      = 2014
PRED_YEAR      = 2019
MIN_TRAIN_YEARS = 6   # relaxed from 8 to get enough backtest series
THRESHOLD25    = 0.25


def predict_at(a, b, cov_aa, cov_ab, cov_bb, pred_year):
    """95% CI for predicted mean fraction at pred_year (delta method on logit)."""
    eta      = a + b * pred_year
    p_hat    = _sigmoid(eta)
    # Var(eta) = Var(a) + pred_year^2 * Var(b) + 2*pred_year*Cov(a,b)
    var_eta  = cov_aa + pred_year ** 2 * cov_bb + 2.0 * pred_year * cov_ab
    se_eta   = math.sqrt(max(0.0, var_eta))
    return p_hat, _sigmoid(eta - Z95 * se_eta), _sigmoid(eta + Z95 * se_eta)


def main():
    with open(DATA, newline="") as f:
        rows = list(csv.DictReader(f))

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

    n_tested     = 0
    n_covered    = 0
    abs_errors   = []
    n_proj_25    = 0   # projected to cross 25% by PRED_YEAR (train fit)
    n_actual_25  = 0   # of those, actually crossed by PRED_YEAR

    for key, pts in sorted(series_map.items()):
        pts.sort()

        train  = [(yr, nir, n) for yr, nir, n in pts if yr <= TRAIN_END]
        if len(train) < MIN_TRAIN_YEARS:
            continue

        obs_pred = [(yr, nir, n) for yr, nir, n in pts
                    if yr == PRED_YEAR and n >= MIN_N]
        if not obs_pred:
            continue

        years_t = [p[0] for p in train]
        y_t     = [p[1] / p[2] for p in train]
        w_t     = [float(p[2]) for p in train]

        try:
            a, b, cov_aa, cov_ab, cov_bb, phi = fit_logit_glm(years_t, y_t, w_t)
        except Exception:
            continue

        p_hat, ci_lo, ci_hi = predict_at(a, b, cov_aa, cov_ab, cov_bb, PRED_YEAR)

        _, nir_obs, n_obs = obs_pred[0]
        p_obs = nir_obs / n_obs

        n_tested += 1
        if ci_lo <= p_obs <= ci_hi:
            n_covered += 1
        abs_errors.append(abs(p_hat - p_obs) * 100.0)

        # 25% threshold: was it projected to cross by PRED_YEAR?
        se_b = math.sqrt(cov_bb)
        if (b - Z95 * se_b) > 0.0:   # upward trend
            if abs(b) > 1e-12:
                yc = (logit(THRESHOLD25) - a) / b
                if yc <= PRED_YEAR:
                    n_proj_25 += 1
                    # Actually crossed: observed PRED_YEAR fraction >= threshold
                    if p_obs >= THRESHOLD25:
                        n_actual_25 += 1

    print(f"Back-test: train ≤ {TRAIN_END}, predict at {PRED_YEAR}")
    print(f"Min training years (N >= {MIN_N}): {MIN_TRAIN_YEARS}")
    print(f"Series with both training data and observed {PRED_YEAR}: {n_tested}")
    if n_tested:
        cov_pct = n_covered / n_tested * 100.0
        mae     = sum(abs_errors) / len(abs_errors)
        print(f"Coverage (observed {PRED_YEAR} inside 95% CI): "
              f"{n_covered}/{n_tested} = {cov_pct:.1f}%")
        print(f"Mean absolute error: {mae:.2f} percentage points")
        if cov_pct < 85.0:
            print(
                f"\nCoverage ({cov_pct:.1f}%) is well below 95%.  "
                "The CI used here is for the model-predicted mean, not a full "
                "prediction interval.  Extrapolating ~5 years ahead inflates "
                "true uncertainty beyond what the delta-method CI captures."
            )

    print(f"\n25% threshold — series projected to cross by {PRED_YEAR}: {n_proj_25}")
    if n_proj_25 > 0:
        hit_pct = n_actual_25 / n_proj_25 * 100.0
        print(f"  of those, actually crossed by {PRED_YEAR}: "
              f"{n_actual_25}/{n_proj_25} = {hit_pct:.0f}%")
        if hit_pct < 50.0:
            print(
                "  Hit rate is low — the model over-projects crossings, "
                "likely because 5-year extrapolation amplifies slope uncertainty."
            )


if __name__ == "__main__":
    main()

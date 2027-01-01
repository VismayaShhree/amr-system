"""
Back-test: fit on data up to TRAIN_END, predict at PRED_YEAR.

Prediction interval (PI) for each series combines:
  (a) model parameter uncertainty at PRED_YEAR (delta method on logit scale)
  (b) quasi-binomial sampling noise for the observed N:
        phi / (N_obs * p_hat * (1 - p_hat))
  Total: se_total = sqrt(Var_model + Var_binom); PI = sigmoid(eta ± Z95 * se_total).

Compares trend model vs two naive baselines:
  (i)  last observed value in training set
  (ii) mean of last 3 observed values in training set

Runs at three horizons: train <= 2016, 2014, 2011 (all predict 2019).

Calibration (section 4):
  k = 95th percentile of |z_i| where z_i = (logit(p_obs_adj) - eta_hat) / se_total.
  Continuity-corrected p_obs_adj = (N_I_R + 0.5) / (N + 1).
  Widening factor = k / Z95.  Applied to year_ci_low/year_ci_high in clock.csv;
  original values saved as year_ci_low_raw / year_ci_high_raw.
  WARNING: calibration is from the train<=2014 backtest on 1999-2019 data and
  is an approximation.  Run clock.py first, then backtest.py.

Output: prints results, updates data/clock.csv in-place.
"""

import collections
import csv
import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from clock import fit_logit_glm, logit, _sigmoid, Z95, MIN_N, _CI_SPAN_UNINFORMATIVE

DATA      = os.path.join(os.path.dirname(__file__), "data", "raw", "summary_AMR_filtered.csv")
CLOCK_CSV = os.path.join(os.path.dirname(__file__), "data", "clock.csv")

PRED_YEAR        = 2019
MIN_TRAIN_YEARS  = 6
THRESHOLD25      = 0.25
_CALIB_HORIZON   = 2014   # horizon used to compute calibration factor


# ── data loading ─────────────────────────────────────────────────────────────

def _load_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def _build_series_map(rows):
    m = collections.defaultdict(list)
    for r in rows:
        try:
            n   = int(r["N"])
            nir = int(r["N_I_R"])
        except ValueError:
            continue
        if n < MIN_N:
            continue
        m[(r["Country"], r["Pathogen"], r["Antibiotic"])].append(
            (int(r["Year"]), nir, n)
        )
    for v in m.values():
        v.sort()
    return m


# ── per-series backtest ───────────────────────────────────────────────────────

def run_backtest(series_map, train_end, pred_year=PRED_YEAR,
                 min_train_years=MIN_TRAIN_YEARS):
    """
    Fit logistic GLM on data up to train_end, predict at pred_year.
    Returns list of dicts with all per-series comparison data.
    """
    results = []
    for key, pts in sorted(series_map.items()):
        train   = [(yr, nir, n) for yr, nir, n in pts if yr <= train_end]
        if len(train) < min_train_years:
            continue
        obs_yr  = [(yr, nir, n) for yr, nir, n in pts
                   if yr == pred_year and n >= MIN_N]
        if not obs_yr:
            continue

        years_t = [p[0] for p in train]
        y_t     = [p[1] / p[2] for p in train]
        w_t     = [float(p[2]) for p in train]

        try:
            a, b, cov_aa, cov_ab, cov_bb, phi = fit_logit_glm(years_t, y_t, w_t)
        except Exception:
            continue

        _, nir_obs, n_obs = obs_yr[0]
        p_obs = nir_obs / n_obs

        # Model prediction at pred_year
        eta_hat = a + b * pred_year
        p_hat   = _sigmoid(eta_hat)

        # (a) Model variance on logit scale (delta method)
        var_model = cov_aa + pred_year**2 * cov_bb + 2.0 * pred_year * cov_ab

        # (b) Quasi-binomial observation noise at pred_year
        #     Var(logit(y_new)) ≈ phi / (N_obs * p_hat * (1-p_hat))
        denom     = max(1e-6, p_hat * (1.0 - p_hat))
        var_binom = phi / (n_obs * denom)

        se_total = math.sqrt(max(0.0, var_model + var_binom))
        se_model = math.sqrt(max(0.0, var_model))

        # 95% PI for new observation (model + binomial noise)
        pi_lo = _sigmoid(eta_hat - Z95 * se_total)
        pi_hi = _sigmoid(eta_hat + Z95 * se_total)

        # Naive baselines
        last_val    = train[-1][1] / train[-1][2]
        last3       = train[-3:]
        naive_mean3 = sum(p[1] / p[2] for p in last3) / len(last3)

        # Continuity-corrected logit residual (for calibration quantile)
        p_adj = (nir_obs + 0.5) / (n_obs + 1.0)
        z = (logit(p_adj) - eta_hat) / se_total if se_total > 1e-12 else None

        se_b = math.sqrt(cov_bb)
        results.append({
            "key":        key,
            "p_obs":      p_obs,
            "p_hat":      p_hat,
            "pi_lo":      pi_lo,
            "pi_hi":      pi_hi,
            "se_total":   se_total,
            "se_model":   se_model,
            "eta_hat":    eta_hat,
            "z":          z,
            "n_obs":      n_obs,
            "phi":        phi,
            "b":          b,
            "se_b":       se_b,
            "cov_aa":     cov_aa,
            "cov_ab":     cov_ab,
            "cov_bb":     cov_bb,
            "last_val":   last_val,
            "naive_mean3": naive_mean3,
            "train":      train,
        })
    return results


# ── printing ──────────────────────────────────────────────────────────────────

def print_horizon(results, label, pred_year=PRED_YEAR):
    n = len(results)
    if n == 0:
        print(f"  {label}: no series")
        return {}

    covered = sum(1 for r in results if r["pi_lo"] <= r["p_obs"] <= r["pi_hi"])
    cov_pct = covered / n * 100.0

    def ae_stats(preds):
        errs = sorted(abs(p - r["p_obs"]) * 100 for p, r in zip(preds, results))
        mae    = sum(errs) / len(errs)
        mid    = len(errs) // 2
        median = errs[mid] if len(errs) % 2 else (errs[mid-1] + errs[mid]) / 2
        return mae, median

    mae_tr, med_tr = ae_stats([r["p_hat"]       for r in results])
    mae_lv, med_lv = ae_stats([r["last_val"]    for r in results])
    mae_m3, med_m3 = ae_stats([r["naive_mean3"] for r in results])

    beats = mae_tr < min(mae_lv, mae_m3)

    print(f"  {label}")
    print(f"    n={n},  PI coverage (model+binomial noise) = {cov_pct:.1f}%")
    print(f"    {'Method':<16}  {'MAE pp':>8}  {'Median AE pp':>12}")
    print(f"    {'Trend model':<16}  {mae_tr:>8.2f}  {med_tr:>12.2f}")
    print(f"    {'Last value':<16}  {mae_lv:>8.2f}  {med_lv:>12.2f}")
    print(f"    {'Mean last-3':<16}  {mae_m3:>8.2f}  {med_m3:>12.2f}")
    if beats:
        print(f"    Trend model beats both naive baselines on MAE.")
    else:
        print(f"    Trend model does NOT beat naive baselines on MAE.")

    return {
        "n": n, "cov_pct": cov_pct, "beats": beats,
        "mae_tr": mae_tr, "mae_lv": mae_lv, "mae_m3": mae_m3,
        "med_tr": med_tr, "med_lv": med_lv, "med_m3": med_m3,
    }


# ── calibration ───────────────────────────────────────────────────────────────

def compute_k(results):
    """
    k = 95th percentile of |z_i| (continuity-corrected logit residuals / se_total).
    Gives empirically ~95% PI coverage: P(|z_i| <= k) = 0.95.
    """
    zvals = sorted(abs(r["z"]) for r in results if r["z"] is not None)
    if not zvals:
        return Z95
    n   = len(zvals)
    idx = max(0, min(n - 1, math.ceil(0.95 * n) - 1))
    return zvals[idx]


def hit_rate_comparison(results, threshold=THRESHOLD25):
    """
    Among series not already at/above threshold in the last-3 training years:
      Trend model 'projected': slope 95% CI lower bound > 0.
      Naive 'already rising':  last qualifying training value > value 3 entries ago.
    Hit rate = fraction that observed p_obs_2019 >= threshold.
    """
    n_mod_proj = n_mod_hit  = 0
    n_naive_proj = n_naive_hit = 0

    for r in results:
        pts = r["train"]
        last3 = pts[-3:]
        pool_nir = sum(s[1] for s in last3)
        pool_n   = sum(s[2] for s in last3)
        already_above = (pool_nir / pool_n >= threshold) if pool_n else False
        if already_above:
            continue

        # Trend model: statistically significant upward slope
        if (r["b"] - Z95 * r["se_b"]) > 0.0:
            n_mod_proj += 1
            if r["p_obs"] >= threshold:
                n_mod_hit += 1

        # Naive: last training value > value 3 qualifying years ago
        if len(pts) >= 4:
            recent   = pts[-1][1] / pts[-1][2]
            ref_back = pts[-4][1] / pts[-4][2]
        else:
            recent   = pts[-1][1] / pts[-1][2]
            ref_back = pts[0][1]  / pts[0][2]
        if recent > ref_back:
            n_naive_proj += 1
            if r["p_obs"] >= threshold:
                n_naive_hit += 1

    print(f"  25% threshold — hit rates (excl. already-above series):")
    for label, nproj, nhit in [
        ("Trend 'projected'",  n_mod_proj,   n_mod_hit),
        ("Naive 'rising'",     n_naive_proj, n_naive_hit),
    ]:
        if nproj > 0:
            print(f"    {label:<22}: {nhit}/{nproj} = {nhit/nproj*100:.0f}%")
        else:
            print(f"    {label:<22}: no series")


def update_clock_csv(k_factor):
    """
    Read clock.csv.
    Add year_ci_low_raw / year_ci_high_raw (original delta-method CI).
    Replace year_ci_low / year_ci_high with calibrated values (widened by k/Z95).
    Idempotent: uses _raw columns as source if already present.
    """
    with open(CLOCK_CSV, newline="") as f:
        reader    = csv.DictReader(f)
        old_fields = list(reader.fieldnames or [])
        rows      = list(reader)

    new_fields = list(old_fields)
    for col in ("ci_note", "year_ci_low_raw", "year_ci_high_raw"):
        if col not in new_fields:
            new_fields.append(col)

    widen = k_factor / Z95

    for r in rows:
        # Use _raw as source if already stored (idempotent re-runs)
        lo_raw = r.get("year_ci_low_raw", "") or r.get("year_ci_low", "")
        hi_raw = r.get("year_ci_high_raw", "") or r.get("year_ci_high", "")
        yr_str = r.get("year", "")

        r["year_ci_low_raw"]  = lo_raw
        r["year_ci_high_raw"] = hi_raw
        if "ci_note" not in r:
            r["ci_note"] = ""

        if yr_str and lo_raw and hi_raw:
            try:
                yc      = float(yr_str)
                lo      = float(lo_raw)
                hi      = float(hi_raw)
                last_yr = int(float(r.get("last_year", 2019)))
                # Calibrate (widen from raw)
                cal_lo = yc - widen * (yc - lo)
                cal_hi = yc + widen * (hi - yc)
                # Re-clip after calibration: lo >= last_year+1, hi <= last_year+100
                cal_lo = max(round(cal_lo), last_yr + 1)
                cal_hi = min(round(cal_hi), last_yr + 100)
                r["year_ci_low"]  = cal_lo
                r["year_ci_high"] = cal_hi
                # Update ci_note based on calibrated span
                r["ci_note"] = ("uninformative"
                                if (cal_hi - cal_lo) > _CI_SPAN_UNINFORMATIVE else "")
            except ValueError:
                pass

    n_unin = sum(1 for r in rows
                 if r.get("status") == "projected" and r.get("ci_note") == "uninformative")

    with open(CLOCK_CSV, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=new_fields)
        w.writeheader()
        w.writerows(rows)

    print(f"  clock.csv updated: widening factor {widen:.2f}x "
          f"(k = {k_factor:.3f}, Z95 = {Z95:.3f})")
    print(f"  year_ci_low_raw / year_ci_high_raw = original clipped delta-method CI")
    print(f"  year_ci_low / year_ci_high          = calibrated then re-clipped "
          f"(x{widen:.2f} half-width)")
    print(f"  projected rows marked uninformative after calibration: {n_unin}")


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    rows       = _load_rows(DATA)
    series_map = _build_series_map(rows)

    horizons = [
        (2016, "train ≤ 2016, predict 2019 (3-yr gap)"),
        (2014, "train ≤ 2014, predict 2019 (5-yr gap)"),
        (2011, "train ≤ 2011, predict 2019 (8-yr gap)"),
    ]

    print("=== Back-test results ===\n")
    stats_all     = {}
    results_calib = None

    for train_end, label in horizons:
        results = run_backtest(series_map, train_end)
        s = print_horizon(results, label)
        stats_all[train_end] = s
        if train_end == _CALIB_HORIZON:
            results_calib = results
        print()

    # Calibration
    print(f"=== Calibration (train ≤ {_CALIB_HORIZON} backtest) ===")
    if results_calib:
        k     = compute_k(results_calib)
        widen = k / Z95
        n_z   = sum(1 for r in results_calib if r["z"] is not None)
        n_cal = sum(1 for r in results_calib
                    if r["z"] is not None and abs(r["z"]) <= k)
        print(f"  k (95th pct of |z_i|) = {k:.3f}  "
              f"(widening factor = {widen:.2f}x vs Z95 = {Z95:.3f})")
        print(f"  Calibrated PI coverage: {n_cal}/{n_z} = {n_cal/n_z*100:.1f}%  "
              f"(target ~95%)")
        print(f"  Calibration note: approximation from 1999-2019 data; "
              f"extrapolation beyond 2019 is unverified.")
        print()

        hit_rate_comparison(results_calib)
        print()

        print(f"Updating clock.csv ...")
        update_clock_csv(k)
        print()

    # Verdict
    s14 = stats_all.get(2014, {})
    if s14:
        print("=== Verdict (5-yr horizon, train ≤ 2014) ===")
        if s14.get("beats"):
            print(f"  Trend model beats naive baselines "
                  f"(MAE {s14['mae_tr']:.2f} vs last={s14['mae_lv']:.2f}, "
                  f"mean3={s14['mae_m3']:.2f} pp).")
        else:
            print(f"  Trend model does NOT beat naive baselines "
                  f"(MAE trend={s14['mae_tr']:.2f}, last={s14['mae_lv']:.2f}, "
                  f"mean3={s14['mae_m3']:.2f} pp).")
        if s14.get("cov_pct", 0) < 85:
            print(f"  PI coverage {s14['cov_pct']:.1f}% is well below 95% even with "
                  f"binomial noise term; calibration widens intervals further.")


if __name__ == "__main__":
    main()

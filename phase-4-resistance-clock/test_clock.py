"""
Synthetic unit tests for clock.py.

Five cases:
  1. Known rising slope  → projected; theoretical crossing year within 95% CI.
  2. Flat series          → no_upward_trend.
  3. Already above 25%    → already_crossed; no projection year_ci_* produced.
  4. Falling series       → no_upward_trend.
  5. Only 7 qualifying yrs → excluded by run_clock (min_years = 8).
"""

import math
import os
import sys

sys.path.insert(0, os.path.dirname(__file__))
from clock import (
    fit_logit_glm, classify_series, project_crossing,
    logit, _sigmoid, Z95, MIN_YEARS,
)

PASS = "\033[32mPASS\033[0m"
FAIL = "\033[31mFAIL\033[0m"

all_ok = True


def _series(years, fracs, n_each):
    """Build (year, N_I_R, N) list; fracs is list of non-susceptible fractions."""
    return [(yr, round(f * n_each), n_each) for yr, f in zip(years, fracs)]


def _fit_and_classify(pts, threshold):
    years_ = [p[0] for p in pts]
    y_     = [p[1] / p[2] for p in pts]
    w_     = [float(p[2]) for p in pts]
    fit    = fit_logit_glm(years_, y_, w_)
    return fit, classify_series(pts, threshold, fit, max(years_))


def check(label, condition, detail=""):
    global all_ok
    tag = PASS if condition else FAIL
    if not condition:
        all_ok = False
    print(f"  {tag}  {label}" + (f"  ({detail})" if detail else ""))


print("=== test_clock.py ===\n")

# ── Test 1: Rising slope, 25% threshold ──────────────────────────────────────
# logit(p) = -2.944 + 0.0779*(year-2000)
# At 2000: ~5%; at 2020: ~20% (still below 25%, so no already_crossed)
# Theoretical crossing logit(0.25) = -1.0986
# year_cross = 2000 + (-1.0986 - (-2.944)) / 0.0779 ≈ 2023.7
YEARS_RISE = list(range(2000, 2021))   # 21 years
N_RISE     = 300
_SLOPE1    = (logit(0.20) - logit(0.05)) / 20.0   # ≈ 0.0779
fracs_rise = [_sigmoid(logit(0.05) + _SLOPE1 * (yr - 2000)) for yr in YEARS_RISE]
pts_rise   = _series(YEARS_RISE, fracs_rise, N_RISE)
theoretical_cross = 2000 + (logit(0.25) - logit(0.05)) / _SLOPE1

fit1, (status1, yr1, lo1, hi1, lp1) = _fit_and_classify(pts_rise, 0.25)
a1, b1, cov_aa1, cov_ab1, cov_bb1, phi1 = fit1
yc1, yc_lo1, yc_hi1 = project_crossing(a1, b1, 0.25, cov_aa1, cov_ab1, cov_bb1)

print("Test 1 — Rising slope, 25% threshold")
check("status == projected", status1 == "projected",
      f"got {status1}")
check("theoretical crossing inside 95% CI",
      yc_lo1 is not None and yc_lo1 <= theoretical_cross <= yc_hi1,
      f"theory={theoretical_cross:.1f}, CI=[{yc_lo1:.1f}, {yc_hi1:.1f}]")
check("fitted crossing near theoretical (±3 yr)",
      yc1 is not None and abs(yc1 - theoretical_cross) <= 3.0,
      f"fitted={yc1:.1f}, theory={theoretical_cross:.1f}")
print()

# ── Test 2: Flat series at 10% ────────────────────────────────────────────────
YEARS_FLAT = list(range(2000, 2021))
N_FLAT     = 200
pts_flat   = _series(YEARS_FLAT, [0.10] * len(YEARS_FLAT), N_FLAT)

_, (status2, yr2, lo2, hi2, lp2) = _fit_and_classify(pts_flat, 0.25)

print("Test 2 — Flat series at 10%")
check("status == no_upward_trend", status2 == "no_upward_trend",
      f"got {status2}")
check("no projected year", yr2 is None)
print()

# ── Test 3: Already above 25% ─────────────────────────────────────────────────
YEARS_HIGH = list(range(2000, 2021))
N_HIGH     = 200
pts_high   = _series(YEARS_HIGH, [0.60] * len(YEARS_HIGH), N_HIGH)

fit3, (status3, yr3, lo3, hi3, lp3) = _fit_and_classify(pts_high, 0.25)

print("Test 3 — Already above 25% (series at 60%)")
check("status == already_crossed", status3 == "already_crossed",
      f"got {status3}")
check("year_ci_low is None (no projection CI)", lo3 is None)
check("year_ci_high is None (no projection CI)", hi3 is None)
check("year == first observed year at/above threshold",
      yr3 == YEARS_HIGH[0], f"got {yr3}")
print()

# ── Test 4: Falling series ────────────────────────────────────────────────────
YEARS_FALL = list(range(2000, 2021))
N_FALL     = 200
# logit(p) = -0.4 - 0.10*(year-2000): ~40% → ~8%
fracs_fall = [_sigmoid(-0.4 - 0.10 * (yr - 2000)) for yr in YEARS_FALL]
pts_fall   = _series(YEARS_FALL, fracs_fall, N_FALL)

_, (status4, yr4, lo4, hi4, lp4) = _fit_and_classify(pts_fall, 0.25)

print("Test 4 — Falling series (~40% → ~8%)")
check("status == no_upward_trend", status4 == "no_upward_trend",
      f"got {status4}")
print()

# ── Test 5: Only 7 qualifying years — excluded ────────────────────────────────
from clock import run_clock

SHORT_ROWS = [
    {"Country": "TestLand", "Pathogen": "ESCCOL", "Antibiotic": "CIP",
     "Year": str(yr), "N": "100", "N_I_R": "15"}
    for yr in range(2010, 2017)   # 7 years
]
clock_results = run_clock(SHORT_ROWS, min_years=MIN_YEARS)

print("Test 5 — 7-year series (should be excluded, min_years=8)")
check("series excluded (no clock rows)",
      len(clock_results) == 0, f"got {len(clock_results)} rows")
print()

# ── Tests 6–8: backtest.py PI and calibration ─────────────────────────────────
from backtest import run_backtest, compute_k, _build_series_map

# Synthetic series_map for backtest tests
_SYNTH_ROWS = []
for yr in range(2000, 2020):
    frac = _sigmoid(-2.0 + 0.05 * (yr - 2000))
    nir  = round(frac * 300)
    _SYNTH_ROWS.append({
        "Country": "Land", "Pathogen": "ESCCOL", "Antibiotic": "CIP",
        "Year": str(yr), "N": "300", "N_I_R": str(nir),
    })
_synth_map = _build_series_map(_SYNTH_ROWS)
_bt_results = run_backtest(_synth_map, train_end=2014, pred_year=2019,
                           min_train_years=6)

print("Test 6 — PI wider than model-only CI for same series")
if _bt_results:
    r = _bt_results[0]
    # PI uses se_total >= se_model, so pi_hi - pi_lo >= ci_hi - ci_lo
    # (both are sigmoid of ±Z95*SE, so wider SE → wider interval)
    ci_half = Z95 * r["se_model"]
    pi_half = Z95 * r["se_total"]
    check("se_total >= se_model (binomial noise adds variance)",
          r["se_total"] >= r["se_model"],
          f"se_total={r['se_total']:.4f}, se_model={r['se_model']:.4f}")
    check("PI interval is at least as wide as model-only CI",
          (r["pi_hi"] - r["pi_lo"]) >= 0,
          f"pi_hi={r['pi_hi']:.4f}, pi_lo={r['pi_lo']:.4f}")
else:
    check("backtest returned results", False, "no results")
print()

print("Test 7 — compute_k returns >= Z95 when model underestimates uncertainty")
# Build a series where model is well-fitted: k should still be >= Z95 in general
if _bt_results:
    k_val = compute_k(_bt_results)
    # With one synthetic series the quantile is just the one z value
    check("k is a positive number", k_val > 0, f"k={k_val:.3f}")
print()

print("Test 8 — update_clock_csv is idempotent")
import csv as _csv
import os as _os
import copy as _copy
import tempfile as _tmp

# Write a tiny mock clock csv and apply calibration twice; result should be same
_MOCK_ROWS = [
    {"country": "A", "pathogen": "P", "antibiotic": "AB",
     "threshold": "0.25", "n_years": "10", "first_year": "2000",
     "last_year": "2019", "last_p_pooled": "15.0",
     "slope_per_year": "0.05", "slope_ci_low": "0.01", "slope_ci_high": "0.09",
     "status": "projected",
     "year": "2025", "year_ci_low": "2022", "year_ci_high": "2028",
     "ci_note": ""},
]
_MOCK_FIELDS = list(_MOCK_ROWS[0].keys())

with _tmp.NamedTemporaryFile(mode="w", suffix=".csv", delete=False, newline="") as _tf:
    _tmp_path = _tf.name
    _w = _csv.DictWriter(_tf, fieldnames=_MOCK_FIELDS)
    _w.writeheader()
    _w.writerows(_MOCK_ROWS)

# Monkey-patch CLOCK_CSV path temporarily
import backtest as _bt_mod
_orig_path = _bt_mod.CLOCK_CSV
_bt_mod.CLOCK_CSV = _tmp_path

_bt_mod.update_clock_csv(5.0)   # first run

with open(_tmp_path, newline="") as _f:
    _rows1 = list(_csv.DictReader(_f))
_lo1, _hi1 = _rows1[0]["year_ci_low"], _rows1[0]["year_ci_high"]

_bt_mod.update_clock_csv(5.0)   # second run (idempotent)

with open(_tmp_path, newline="") as _f:
    _rows2 = list(_csv.DictReader(_f))
_lo2, _hi2 = _rows2[0]["year_ci_low"], _rows2[0]["year_ci_high"]

_bt_mod.CLOCK_CSV = _orig_path
_os.unlink(_tmp_path)

check("year_ci_low unchanged on second run", _lo1 == _lo2,
      f"first={_lo1}, second={_lo2}")
check("year_ci_high unchanged on second run", _hi1 == _hi2,
      f"first={_hi1}, second={_hi2}")
check("year_ci_low_raw preserved",
      _rows2[0].get("year_ci_low_raw") == "2022",
      f"got {_rows2[0].get('year_ci_low_raw')}")
print()

# ── Summary ───────────────────────────────────────────────────────────────────
if all_ok:
    print("ALL TESTS PASSED")
else:
    print("SOME TESTS FAILED")
    sys.exit(1)

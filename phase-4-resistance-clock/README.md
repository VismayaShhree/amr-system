# Phase 4: Resistance Clock

## Purpose

Phase 4 produces two outputs from the same underlying data:

1. **Annual country resistance index** — a country-level summary of percent non-susceptible (I+R) per pathogen, aggregated to a single index value per country per year. The index is a tracking number: it shows where a country stands and how that has changed over time.

2. **Resistance clock** — per (country, pathogen, antibiotic) combination, a logistic trend fit that projects when non-susceptibility would cross a stated threshold if the past trend continued. The clock is a demonstration only: back-testing shows it does not beat a last-value naive baseline at any tested horizon (3, 5, or 8 years). Projected crossing years and their uncertainty ranges should not be used as actionable forecasts.

## Status

Prototype v0.4.0: index works; clock is a demonstration (does not beat a naive baseline)

---

## Known gaps

- Clock does not beat naive baselines: at every tested horizon (3, 5, 8 years), simply using the last observed value or the mean of the last 3 years has lower MAE than the logistic trend model.
- Data ends 2019: the third-party ECDC TESSy extract (Zenodo 14224680) covers 1999–2019 only; no information after 2019 is included.
- I+R, not R-only: the non-susceptible measure combines intermediate and resistant isolates. Numbers are not directly comparable to R-only reports.
- Third-party copy, no stated licence: Zenodo 14224680 is derived from ECDC TESSy data but is not an official ECDC release and carries no stated licence.
- Accountability layer not built: who publishes the index, on what schedule, and what triggers a policy response are design questions outside this phase.
- GLASS global data not merged into the index: `phase-1-intelligence-layer/data/amr.db` holds WHO GLASS 2017–2020 data for additional countries (Japan, UK, etc.) but is not joined with the ECDC TESSy series used here.
- ECDC Atlas extension to 2025 not used: the ECDC Surveillance Atlas offers data through 2024; only a manual export of Klebsiella carbapenems was explored in `phase-4-resistance-clock/SOURCES.md` and was not incorporated.

---

## Implementation

### Data source

`data/raw/summary_AMR_filtered.csv` (Zenodo 14224680; Emons, Blanquart, Lehtinen; third-party copy of ECDC TESSy data). Measure throughout: **% non-susceptible (intermediate + resistant)** = `N_I_R / N`. Never R-only.

### Index (`index.py` → `data/resistance_index.csv`)

Per country-year:

1. For each pathogen, collect all antibiotic rows with `N >= 30`. Average `N_I_R / N` across antibiotics (require ≥ 2 antibiotics per pathogen-year).
2. Average the per-pathogen rates (require ≥ 3 pathogens per country-year). This is the index, expressed as percent non-susceptible.

**Departures from `phase-2-economic-model/need_adjust.py`:**

| Aspect | Phase 2 | Phase 4 |
|--------|---------|---------|
| Measure | R-only (resistant_count / total_isolates) | I+R non-susceptible (N_I_R / N) |
| Temporal | Pooled 2017–2020 | Annual (one index per year) |
| Row filter | total_isolates ≥ 100 | N ≥ 30 |
| Per-pathogen rate | Pooled: sum(res) / sum(tot) | Averaged: mean(N_I_R/N) per antibiotic |
| Antibiotic inclusion | Qualifying pairs with ≥ 15 countries | Any antibiotic with N ≥ 30 |
| Pathogen requirement | None (uses whatever qualifying pairs exist) | ≥ 3 pathogens per country-year |
| Country minimum | 5,000 total isolates (imputation flag) | None |

### Clock (`clock.py` → `data/clock.csv`)

For each (country, pathogen, antibiotic) series with at least 8 qualifying years (N ≥ 30):

- Fit binomial GLM, logit link, year as predictor, weights = N (IRLS, pure Python/stdlib).
- Apply quasi-binomial dispersion: φ = max(1, Pearson χ²/df). CI on slope widened by √φ when φ > 1.
- `slope_per_year`, `slope_ci_low`, `slope_ci_high` are on the **logit scale** (logit-units per year), not the probability scale. A logit-scale slope of +0.05 means roughly +5 percentage points per year at 50% non-susceptible.

**Thresholds:** 25% and 50% non-susceptible.

**Status assignment (exactly one per series × threshold):**

| Status | Condition | `year` column |
|--------|-----------|---------------|
| `already_crossed` | Pooled last-3 observed years ≥ threshold | First observed year at/above threshold |
| `no_upward_trend` | 95% CI of logit-scale slope includes zero or is negative | — |
| `projected` | Upward slope CI, projected crossing ≤ last year + 50 | Projected crossing year (95% CI from delta method) |
| `beyond_horizon` | Upward slope CI, projected crossing > last year + 50 | Projected crossing year (95% CI) |

---

## Results

**The trend clock does not beat the naive baselines at any tested horizon. Treat the clock as a demonstration only, not a deployable forecasting tool.**

### Index

- 357 country-year rows; 23 countries; years 1999–2019.
- Index range: **3.20%–44.55%** mean % non-susceptible (I+R).
- Chart: `data/index_over_time.png` (8 countries: Greece, Italy, Poland, Spain, France, United Kingdom, Germany, Sweden — chosen to span the full resistance range).

### Clock

| Status | 25% threshold | 50% threshold |
|--------|:---:|:---:|
| already_crossed | 223 | 100 |
| no_upward_trend | 349 | 412 |
| projected | 130 | 176 |
| beyond_horizon | 4 | 18 |

Clock year CI columns in `data/clock.csv`:
- `year_ci_low_raw` / `year_ci_high_raw` — original delta-method CI (model parameter uncertainty only).
- `year_ci_low` / `year_ci_high` — calibrated CI, widened 2.65× (see Calibration below).

Chart: `data/clock_status.png`.

### Back-test (predict 2019, three training horizons)

The prediction interval (PI) combines model parameter uncertainty (delta method on logit scale) with quasi-binomial observation noise (`phi / (N × p̂ × (1−p̂))`). Even with binomial noise included, coverage is well below 95%.

| Horizon | n | PI coverage | Trend MAE pp | Last-value MAE pp | Mean-3 MAE pp | Trend beats? |
|---------|---|:-----------:|:---:|:---:|:---:|:---:|
| train ≤ 2016 (3-yr gap) | 593 | 66.9% | 6.00 | 4.11 | 4.09 | No |
| train ≤ 2014 (5-yr gap) | 550 | 61.8% | 8.53 | 4.63 | 4.44 | No |
| train ≤ 2011 (8-yr gap) | 506 | 57.7% | 15.58 | 5.61 | 5.70 | No |

The trend model's mean absolute error is roughly twice that of simply using the last observed value, at every horizon tested. Coverage falls as the gap grows: 66.9% at 3 years, 57.7% at 8 years.

### 25% threshold hit rates (train ≤ 2014)

Among series not already above 25% in the last 3 training years:

| Rule | Predicted to cross | Actually crossed | Hit rate |
|------|:-:|:-:|:-:|
| Trend model (slope CI > 0) | 140 | 7 | 5% |
| Naive "already rising" (last value > value 3yr ago) | 200 | 13 | 6% |

Both rules have near-zero hit rates and are essentially equivalent. Neither is useful for predicting threshold crossings at this horizon.

### Calibration

Calibration is from the train ≤ 2014 back-test on 1999–2019 data and is an approximation. Do not treat the calibrated intervals as verified out-of-sample.

- k (95th percentile of |z_i|, continuity-corrected) = **5.184**
- Widening factor = k / Z₉₅ = **2.65×**
- Calibrated PI coverage at k = **95.1%** (target: ~95%)

The calibrated half-width (k × se_total) is applied to the clock's crossing-year CI. The CI for the crossing year is derived from model parameter uncertainty only (not binomial noise), so the calibration is carried over as an approximation.

### What the uncertainty ranges mean

The `year_ci_low` / `year_ci_high` columns in `clock.csv` are empirically calibrated intervals. They represent the range within which the true crossing year might fall *if* the past trend continues linearly on the logit scale. They do not account for trend reversals, policy interventions, or data limitations. At the 5-year horizon, the model is no more accurate than holding last year's value constant.

---

## Limitations

1. **I+R, not R-only.** The non-susceptible fraction (intermediate + resistant) is higher than the resistant-only fraction. Numbers are not directly comparable to R-only surveillance reports.
2. **Data ends 2019.** No information after 2019. The clock extrapolates forward from a baseline that is now at least 5 years old.
3. **Inpatient invasive isolates only** (`patientType = INPAT`; bloodstream and CSF). Community or outpatient resistance is not captured.
4. **Third-party copy of ECDC data, no stated licence.** Zenodo 14224680 is derived from ECDC TESSy data but is not an official ECDC release and carries no stated licence. Results should not be cited as official ECDC statistics.
5. **Trend extrapolation is not a forecast.** The clock assumes the past linear trend on the logit scale continues unchanged. Resistance dynamics are non-linear; interventions, outbreaks, or policy changes can break the trend at any time.
6. **The trend clock does not outperform the naive baseline.** MAE at 5 years is approximately twice that of the last-observed-value baseline. The clock is a demonstration of the methodology, not a deployable tool.
7. **Calibration is an approximation.** The 2.65× CI widening is derived from a single backtest on historical data (1999–2019). It has not been validated on held-out datasets.
8. **Thresholds are a policy choice.** The 25% and 50% thresholds used here have no clinical or regulatory basis beyond being round numbers. Any actionable threshold requires expert and policy input.
9. **"Accountability" not built.** Who publishes the index, on what schedule, and what triggers a formal response are policy design questions outside the scope of this phase.

---

## Feasibility Numbers (from `phase-1-intelligence-layer/data/amr.db`, table `resistance`)

Data run on: 2026-12-31. All numbers are read-only queries; the database was not modified.

**Year range (GLASS data):** 2017–2020 (4 years total).

| Metric | Value |
|--------|-------|
| Distinct (country, pathogen, antibiotic) combinations | 2,198 |
| Combinations with ≥ 3 distinct years | 810 |
| Combinations with ≥ 4 distinct years | 810 |
| Countries with ≥ 3 pathogen-drug pairs having ≥ 3 years | 32 |

Note: Distribution is bimodal — combinations have exactly 1 year (1,388) or exactly 4 years (810).

**Top 15 combinations by total isolates** (all 4 years; % is isolate-weighted non-susceptible across specimens per year):

| Country | Pathogen | Antibiotic | 2017 % | 2018 % | 2019 % | 2020 % | Total isolates |
|---------|----------|------------|--------|--------|--------|--------|----------------|
| United Kingdom | Escherichia coli | Ciprofloxacin | 10.52 | 10.92 | 10.84 | 10.90 | 3,039,993 |
| United Kingdom | Escherichia coli | Ampicillin | 51.57 | 50.69 | 48.85 | 49.59 | 2,762,706 |
| Japan | Escherichia coli | Levofloxacin | 35.89 | 33.64 | 34.28 | 34.41 | 1,817,447 |
| Japan | Escherichia coli | Meropenem | 0.07 | 0.04 | 0.04 | 0.04 | 1,809,814 |
| Japan | Escherichia coli | Ceftazidime | 9.50 | 9.23 | 10.28 | 10.12 | 1,772,558 |
| Japan | Escherichia coli | Ampicillin | 46.11 | 44.15 | 44.51 | 43.66 | 1,713,031 |
| Japan | Escherichia coli | Cefepime | 13.11 | 12.75 | 13.76 | 13.44 | 1,651,216 |
| Japan | Escherichia coli | Imipenem | 0.03 | 0.03 | 0.03 | 0.03 | 1,630,054 |
| United Kingdom | Escherichia coli | Ertapenem | 0.15 | 0.13 | 0.14 | 0.16 | 1,484,236 |
| Japan | Escherichia coli | Cefotaxime | 22.33 | 21.01 | 21.85 | 21.73 | 1,348,858 |
| United Kingdom | Escherichia coli | Meropenem | 0.05 | 0.04 | 0.04 | 0.04 | 1,299,507 |
| Japan | Escherichia coli | Ceftriaxone | 22.50 | 21.63 | 22.39 | 22.49 | 1,280,374 |
| Japan | Escherichia coli | Ciprofloxacin | 37.17 | 35.35 | 35.84 | 35.95 | 952,206 |
| United Kingdom | Escherichia coli | Ceftazidime | 12.12 | 14.05 | 10.86 | 10.00 | 918,217 |
| Sweden | Escherichia coli | Ciprofloxacin | 11.78 | 12.30 | 11.12 | 10.68 | 836,059 |

Full coverage table: `data/years_coverage.csv` (2,198 rows: country, pathogen, antibiotic, n_years, total_isolates).

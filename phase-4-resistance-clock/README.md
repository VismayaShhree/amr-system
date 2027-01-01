# Phase 4: Resistance Clock

## Purpose

Phase 4 produces two outputs from the same underlying data:

1. **Annual country resistance index** — a transparent, country-level summary of percent non-susceptible (I+R) per pathogen, aggregated to a single index value per country per year.

2. **Resistance clock** — per (country, pathogen, antibiotic) combination, a trend fit estimating how many years remain until non-susceptibility crosses a stated threshold.

The goal is to give policymakers a number they can track annually and a forward-looking signal they can act on before a threshold is crossed.

## Status

Prototype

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

Chart: `data/clock_status.png`.

### Back-test (train ≤ 2014, predict 2019)

- Series tested: 550 (with ≥ 6 qualifying years up to 2014 and observed 2019 value).
- Coverage of observed 2019 value inside 95% CI: **48.9%** — well below 95%.
  The CI is for the model-predicted mean fraction, not a full prediction interval (which would also include binomial observation noise). Extrapolating ~5 years ahead inflates true uncertainty beyond what the delta-method CI captures.
- Mean absolute error at 2019: **8.53 percentage points**.
- 25% threshold — series projected to cross by 2019: 136; actually crossed: 79 (58%). The 42% false-positive rate reflects over-projection from extrapolating short linear trends.

---

## Limitations

1. **I+R, not R-only.** The non-susceptible fraction (intermediate + resistant) is higher than the resistant-only fraction. Numbers are not directly comparable to R-only surveillance reports.
2. **Data ends 2019.** No information after 2019. The clock extrapolates forward from a baseline that is now at least 5 years old.
3. **Inpatient invasive isolates only** (`patientType = INPAT`; bloodstream and CSF). Community or outpatient resistance is not captured.
4. **Third-party copy of ECDC data, no stated licence.** Zenodo 14224680 is derived from ECDC TESSy data but is not an official ECDC release and carries no stated licence. Results should not be cited as official ECDC statistics.
5. **Trend extrapolation is not a forecast.** The clock assumes the past linear trend on the logit scale continues unchanged. Resistance dynamics are non-linear; interventions, outbreaks, or policy changes can break the trend at any time.
6. **Thresholds are a policy choice.** The 25% and 50% thresholds used here have no clinical or regulatory basis beyond being round numbers. Any actionable threshold requires expert and policy input.
7. **"Accountability" not built.** Who publishes the index, on what schedule, and what triggers a formal response are policy design questions outside the scope of this phase.
8. **Back-test coverage is 49%, not 95%.** The logit-scale CI captures parameter uncertainty in the model mean but not the full predictive uncertainty over a 5-year extrapolation horizon.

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

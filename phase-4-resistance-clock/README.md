# Phase 4: Resistance Clock

## Purpose

Phase 4 produces two outputs from the same underlying data:

1. **Annual country resistance index** — a transparent, country-level summary of percent resistance per pathogen, aggregated to a single index value per country per year. The method is the same as the index in `phase-2-economic-model/need_adjust.py`: a simple average of per-pathogen pooled resistance rates, with a 5,000-isolate minimum for a country to receive a primary (non-imputed) value.

2. **Resistance clock** — per bug-drug-country combination, a trend fit over available years that estimates how many years remain until resistance crosses a stated threshold. The threshold value and the minimum number of years required to fit the trend are open design choices (see Open Questions).

The goal is to give policymakers a number they can track annually and a forward-looking signal they can act on before a threshold is crossed.

## Status

Planning

---

## Draft Definitions

> **This section is a draft.** Nothing here is final. All quantities, thresholds, and rules are placeholders subject to change once open questions are resolved.

### Index (annual country resistance score)

- For each country and year, compute the pooled percent resistance per pathogen across qualifying antibiotic-country pairs.
- Qualifying pairs: `total_isolates >= 100` within the year (consistent with Phase 2 filtering).
- Country-level index: simple average of per-pathogen rates (not a global ratio of all resistant / all tested).
- Countries with fewer than 5,000 total isolates over the qualifying pairs are flagged as imputed and excluded from primary rankings.
- Method is intentionally identical to `phase-2-economic-model/need_adjust.py` lines 42–126 so the two phases share a common reference figure.

### Clock (years to threshold)

- For each (country, pathogen, antibiotic) triple with at least *N* years of data (N is an open choice), fit a linear trend to percent_resistant over time.
- Extrapolate to find the year when the fitted line crosses a stated threshold *T* (T is an open choice; candidate values include 50%, 25%, and clinical breakpoints).
- Report: current percent, trend slope per year, estimated years to threshold, and a confidence flag based on year count and R².
- Combinations with flat or declining trends report "not approaching threshold".
- No clock value is produced for combinations with fewer than *N* years of data.

---

## Open Questions

- **Which threshold?** The clock needs a single resistance percentage as the alarm level. Candidates: 25% (early warning), 50% (majority resistant), or drug-class-specific clinical breakpoints. This is a policy design question left for later.
- **How many years are enough?** With only 4 years available in the current data (2017–2020), all trend fits are extrapolations over a very short baseline. The minimum year count *N* required before fitting is unresolved. Even N=3 leaves one degree of freedom for a linear fit.
- **Accountability design** — who publishes the index, how often, and what triggers a formal policy response — is a policy design question left for later and outside the scope of this phase.
- **Specimen pooling** — the resistance table has multiple rows per (country, pathogen, antibiotic, year) when multiple specimen types are present. The correct pooling rule (sum isolates, then recompute percent; or average rates; or restrict to a single specimen type) is unresolved.
- **Index extrapolation vs. clock** — the index is backward-looking (what resistance was); the clock is forward-looking (when it will cross a threshold). The relationship between them, and whether a single threshold applies across all pathogens, is an open design question.

---

## Feasibility Numbers (from `phase-1-intelligence-layer/data/amr.db`, table `resistance`)

Data run on: 2026-12-31. All numbers are read-only queries; the database was not modified.

**Year range:** 2017–2020 (4 years total).

**Coverage summary:**

| Metric | Value |
|--------|-------|
| Distinct (country, pathogen, antibiotic) combinations | 2,198 |
| Combinations with ≥ 3 distinct years | 810 |
| Combinations with ≥ 4 distinct years | 810 |
| Countries with ≥ 3 pathogen-drug pairs having ≥ 3 years | 32 |

Note: The distribution is bimodal — combinations have either exactly 1 year (1,388) or exactly 4 years (810). No combination has 2 or 3 years. This likely reflects source-level aggregation: some datasets cover a single year while others span all four.

**Top 15 combinations by total isolates** (all have 4 years of data; percent_resistant is isolate-weighted across specimens per year):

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

Full coverage table saved to `data/years_coverage.csv` (2,198 rows, columns: country, pathogen, antibiotic, n_years, total_isolates).

---

## Next Steps (not started)

- Resolve open questions above before writing any fitting or index code.
- Decide specimen pooling rule.
- Review SOURCES.md for additional country coverage beyond GLASS 2017–2020.

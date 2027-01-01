"""
Build data/resistance_index.csv.

Structure mirrors phase-2-economic-model/need_adjust.py (per-pathogen average),
with the following departures documented in README.md:
  1. Annual index (not pooled across years).
  2. Measure is non-susceptible (I+R): N_I_R / N, never R-only.
  3. Per-antibiotic rate averaged within pathogen (not pooled N_I_R/N).
  4. Minimum N >= 30 per antibiotic-year row (phase-2 uses >= 100).
  5. Minimum 2 antibiotics per pathogen-year to include that pathogen.
  6. Minimum 3 pathogens per country-year to include that country-year.
  7. No 5 000-isolate floor per country (phase-2 uses _MIN_ISOLATES = 5000).
  8. No qualifying-pair filter by cross-country coverage.
"""

import collections
import csv
import os

DATA = os.path.join(os.path.dirname(__file__), "data", "raw", "summary_AMR_filtered.csv")
OUT  = os.path.join(os.path.dirname(__file__), "data", "resistance_index.csv")

MIN_N          = 30   # minimum isolates per antibiotic-year row
MIN_AB_PER_PAT = 2    # antibiotics needed per pathogen-year
MIN_PAT_PER_CY = 3    # pathogens needed per country-year


def load_rows(path=DATA):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def build_index(rows):
    # country -> year -> pathogen -> [non-susceptible fraction per antibiotic]
    buckets = collections.defaultdict(
        lambda: collections.defaultdict(lambda: collections.defaultdict(list))
    )
    for r in rows:
        try:
            n   = int(r["N"])
            nir = int(r["N_I_R"])
        except ValueError:
            continue
        if n < MIN_N:
            continue
        buckets[r["Country"]][int(r["Year"])][r["Pathogen"]].append(nir / n)

    results = []
    for country in sorted(buckets):
        for year in sorted(buckets[country]):
            pathogen_rates = []
            n_pairs = 0
            for pathogen, fracs in buckets[country][year].items():
                if len(fracs) >= MIN_AB_PER_PAT:
                    pathogen_rates.append(sum(fracs) / len(fracs))
                    n_pairs += len(fracs)
            if len(pathogen_rates) >= MIN_PAT_PER_CY:
                results.append({
                    "country":     country,
                    "year":        year,
                    # index expressed as percent non-susceptible
                    "index":       round(sum(pathogen_rates) / len(pathogen_rates) * 100, 4),
                    "n_pathogens": len(pathogen_rates),
                    "n_pairs":     n_pairs,
                })
    return results


def main():
    rows = load_rows()
    results = build_index(rows)
    os.makedirs(os.path.join(os.path.dirname(__file__), "data"), exist_ok=True)
    with open(OUT, "w", newline="") as f:
        w = csv.DictWriter(
            f, fieldnames=["country", "year", "index", "n_pathogens", "n_pairs"]
        )
        w.writeheader()
        w.writerows(results)

    idxs     = [r["index"] for r in results]
    countries = sorted({r["country"] for r in results})
    years_all = sorted({r["year"]    for r in results})

    print(f"Wrote {len(results)} rows → {OUT}")
    print(f"Countries ({len(countries)}): {', '.join(countries)}")
    print(f"Year range: {min(years_all)}–{max(years_all)}")
    print(f"Index range: {min(idxs):.2f}%–{max(idxs):.2f}% non-susceptible (I+R)")
    return results


if __name__ == "__main__":
    main()

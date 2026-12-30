import os
import sqlite3
from collections import defaultdict

from fair_share import split_target

_DB = os.path.join(
    os.path.dirname(__file__),
    "..", "phase-1-intelligence-layer", "data", "amr.db"
)

# GLASS country name → World Bank ISO3
GLASS_TO_ISO3 = {
    "Japan": "JPN",
    "United Kingdom of Great Britain and Northern Ireland": "GBR",
    "Germany": "DEU",
    "Sweden": "SWE",
    "Finland": "FIN",
    "Greece": "GRC",
    "Italy": "ITA",
    "France": "FRA",
    "Netherlands": "NLD",
    "Austria": "AUT",
    "Malta": "MLT",
    "Czechia": "CZE",
    "Poland": "POL",
    "Ireland": "IRL",
    "Lithuania": "LTU",
    "Croatia": "HRV",
    "Latvia": "LVA",
    "Luxembourg": "LUX",
    "Cyprus": "CYP",
}

_CASE_EXPR = "\n".join(
    f"      WHEN '{name}' THEN '{iso}'" for name, iso in GLASS_TO_ISO3.items()
)

# Excluded pair: dominates E. coli and was removed by decision.
_EXCLUDED_PAIRS = {("Escherichia coli", "Tinidazole")}

_MIN_ISOLATES = 5000

_RAW_SQL = f"""
WITH mapped AS (
  SELECT
    CASE country
{_CASE_EXPR}
      ELSE NULL
    END AS iso3,
    pathogen, antibiotic, total_isolates, resistant_count
  FROM resistance
  WHERE year BETWEEN 2017 AND 2020 AND total_isolates >= 100
)
SELECT iso3, pathogen, antibiotic,
       SUM(resistant_count) AS res,
       SUM(total_isolates)  AS tot
FROM mapped
WHERE iso3 IS NOT NULL
GROUP BY iso3, pathogen, antibiotic
ORDER BY iso3, pathogen, antibiotic
"""


def load_resistance_index(db_path=None):
    """Return (pairs, index_by_country).

    pairs: qualifying (pathogen, antibiotic) pairs after exclusions.
    index_by_country: {iso3: mean per-pathogen resistance rate}.

    Qualifying: >= 15 mapped-country coverage, excluding _EXCLUDED_PAIRS.
    Index: simple average of per-pathogen pooled rates (not a global ratio).
    Countries with < _MIN_ISOLATES total isolates are treated as imputed.
    """
    path = db_path or _DB
    uri = f"file:{os.path.abspath(path)}?mode=ro"
    con = sqlite3.connect(uri, uri=True)
    try:
        rows = con.execute(_RAW_SQL).fetchall()
    finally:
        con.close()

    # Build pair → set of countries with data
    pair_countries = defaultdict(set)
    for iso3, pathogen, antibiotic, res, tot in rows:
        pair_countries[(pathogen, antibiotic)].add(iso3)

    # Qualifying pairs: >= 15 country coverage, minus excluded
    qualifying = {
        pair for pair, iso3s in pair_countries.items()
        if len(iso3s) >= 15 and pair not in _EXCLUDED_PAIRS
    }
    pairs = sorted(qualifying)

    print(f"Final qualifying pairs ({len(pairs)}):")
    for p, a in pairs:
        print(f"  {p} | {a}")

    # Per (iso3, pathogen): aggregate resistant and total over qualifying antibiotics
    country_pathogen_res = defaultdict(lambda: defaultdict(int))
    country_pathogen_tot = defaultdict(lambda: defaultdict(int))
    country_total = defaultdict(int)
    for iso3, pathogen, antibiotic, res, tot in rows:
        if (pathogen, antibiotic) in qualifying:
            country_pathogen_res[iso3][pathogen] += res
            country_pathogen_tot[iso3][pathogen] += tot
            country_total[iso3] += tot

    # Compute index = simple average of per-pathogen rates; apply min-sample rule
    index_by_country = {}
    dropped = []
    all_iso3s = set(country_pathogen_res.keys())
    for iso3 in sorted(all_iso3s):
        if country_total[iso3] < _MIN_ISOLATES:
            dropped.append(iso3)
            continue
        rates = []
        for pathogen in country_pathogen_res[iso3]:
            tot = country_pathogen_tot[iso3][pathogen]
            if tot > 0:
                rates.append(country_pathogen_res[iso3][pathogen] / tot)
        if rates:
            index_by_country[iso3] = sum(rates) / len(rates)

    if dropped:
        print(f"Countries dropped (< {_MIN_ISOLATES} isolates over qualifying pairs): "
              f"{', '.join(sorted(dropped))}")

    return pairs, index_by_country


def adjusted_split(target, gdp_by_country, index_by_country, alpha):
    """GDP-proportional payment with resistance-index adjustment.

    Imputed countries (no index) pay exactly their alpha=0 share.
    Indexed countries are rescaled so their combined payment equals their
    combined alpha=0 payment; only their relative shares shift with alpha.
    Total always equals target.

    alpha=0 is identical to split_target from fair_share.py.
    """
    if alpha < 0:
        raise ValueError(f"alpha must be >= 0, got {alpha}")
    for c, idx in index_by_country.items():
        if idx <= 0:
            raise ValueError(f"index must be > 0 for {c}, got {idx}")

    if alpha == 0:
        return split_target(target, gdp_by_country)

    total_gdp = sum(gdp_by_country.values())
    if total_gdp == 0:
        raise ValueError("Total GDP is zero")

    indexed = {c: gdp for c, gdp in gdp_by_country.items() if c in index_by_country}
    imputed = {c: gdp for c, gdp in gdp_by_country.items() if c not in index_by_country}

    # Imputed countries: pay their alpha=0 share exactly
    result = {c: target * gdp / total_gdp for c, gdp in imputed.items()}

    if not indexed:
        return result

    # Budget for indexed countries = their combined alpha=0 payment
    indexed_budget = sum(target * gdp / total_gdp for gdp in indexed.values())

    # GDP-weighted mean index over indexed countries (reference point)
    total_indexed_gdp = sum(indexed.values())
    reference = (
        sum(index_by_country[c] * indexed[c] for c in indexed) / total_indexed_gdp
    )

    # Weights within indexed group
    weights = {c: gdp * (index_by_country[c] / reference) ** alpha for c, gdp in indexed.items()}
    total_weight = sum(weights.values())
    if total_weight == 0:
        raise ValueError("Total indexed weight is zero")

    for c, w in weights.items():
        result[c] = indexed_budget * w / total_weight

    return result


if __name__ == "__main__":
    pairs, index = load_resistance_index()
    print()
    print(f"{'Country':<6}  {'Index':>8}")
    for iso3, idx in sorted(index.items()):
        print(f"{iso3:<6}  {idx:>8.4f}")

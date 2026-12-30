import os
import sqlite3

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

_PAIRS_SQL = f"""
WITH mapped AS (
  SELECT
    CASE country
{_CASE_EXPR}
      ELSE NULL
    END AS iso3,
    pathogen, antibiotic, total_isolates, resistant_count
  FROM resistance
  WHERE year BETWEEN 2017 AND 2020 AND total_isolates >= 100
),
pairs AS (
  SELECT pathogen, antibiotic
  FROM mapped WHERE iso3 IS NOT NULL
  GROUP BY pathogen, antibiotic
  HAVING COUNT(DISTINCT iso3) >= 15
)
SELECT p.pathogen, p.antibiotic
FROM pairs p
ORDER BY p.pathogen, p.antibiotic
"""

_INDEX_SQL = f"""
WITH mapped AS (
  SELECT
    CASE country
{_CASE_EXPR}
      ELSE NULL
    END AS iso3,
    pathogen, antibiotic, total_isolates, resistant_count
  FROM resistance
  WHERE year BETWEEN 2017 AND 2020 AND total_isolates >= 100
),
pairs AS (
  SELECT pathogen, antibiotic
  FROM mapped WHERE iso3 IS NOT NULL
  GROUP BY pathogen, antibiotic
  HAVING COUNT(DISTINCT iso3) >= 15
)
SELECT m.iso3,
       SUM(m.resistant_count) AS res,
       SUM(m.total_isolates)  AS tot
FROM mapped m JOIN pairs p ON m.pathogen = p.pathogen AND m.antibiotic = p.antibiotic
WHERE m.iso3 IS NOT NULL
GROUP BY m.iso3
ORDER BY m.iso3
"""


def load_resistance_index(db_path=None):
    """Return (pairs, index_by_country).

    pairs: list of (pathogen, antibiotic) with >= 15 country coverage.
    index_by_country: {iso3: resistant_count / total_isolates} over those pairs.
    """
    path = db_path or _DB
    uri = f"file:{os.path.abspath(path)}?mode=ro"
    con = sqlite3.connect(uri, uri=True)
    try:
        pairs = [(r[0], r[1]) for r in con.execute(_PAIRS_SQL)]
        rows = con.execute(_INDEX_SQL).fetchall()
    finally:
        con.close()

    index_by_country = {iso3: res / tot for iso3, res, tot in rows if tot > 0}
    return pairs, index_by_country


def adjusted_split(target, gdp_by_country, index_by_country, alpha):
    """GDP-proportional payment with resistance-index adjustment.

    weight_i = gdp_i * (index_i / reference)^alpha   if index_i known
    weight_i = gdp_i * 1                              otherwise (imputed at reference)
    reference = GDP-weighted mean index over countries that have an index.
    alpha=0 is identical to split_target from fair_share.py.
    """
    if alpha < 0:
        raise ValueError(f"alpha must be >= 0, got {alpha}")
    for c, idx in index_by_country.items():
        if idx <= 0:
            raise ValueError(f"index must be > 0 for {c}, got {idx}")

    if alpha == 0:
        return split_target(target, gdp_by_country)

    # GDP-weighted mean index (only countries that have both GDP and index)
    total_gdp_indexed = sum(
        gdp_by_country[c] for c in index_by_country if c in gdp_by_country
    )
    if total_gdp_indexed == 0:
        raise ValueError("No countries have both GDP and an index")
    reference = sum(
        index_by_country[c] * gdp_by_country[c]
        for c in index_by_country if c in gdp_by_country
    ) / total_gdp_indexed

    weights = {}
    for c, gdp in gdp_by_country.items():
        if c in index_by_country:
            factor = (index_by_country[c] / reference) ** alpha
        else:
            factor = 1.0
        weights[c] = gdp * factor

    total_weight = sum(weights.values())
    if total_weight == 0:
        raise ValueError("Total weight is zero")
    return {c: target * w / total_weight for c, w in weights.items()}


if __name__ == "__main__":
    pairs, index = load_resistance_index()
    print(f"Qualifying pathogen+antibiotic pairs ({len(pairs)}):")
    for p, a in pairs:
        print(f"  {p} | {a}")
    print()
    print(f"{'Country':<6}  {'Index':>8}")
    for iso3, idx in sorted(index.items()):
        print(f"{iso3:<6}  {idx:>8.4f}")

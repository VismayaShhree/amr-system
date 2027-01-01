#!/usr/bin/env python3
"""Reproduce data/peptide_coverage.csv from Phase 1 amr.db.

Alert definition (Phase 1 match.py / config.py defaults):
  - DEFAULT_RESISTANCE_THRESHOLD = 50.0 %  (code default)
  - Phase 1 production reports used 25 %    (CLI --min-pct override)
  - DEFAULT_MIN_ISOLATES = 100              per country-year row
  - Window: most recent 3 years of data (GLASS covers 2018-2020)
  - Antibiotics evaluated independently, not pooled

Usage:
    python coverage.py [--min-pct PCT] [--out PATH]
Defaults: --min-pct 25.0  --out data/peptide_coverage.csv
"""
from __future__ import annotations
import argparse, re, sqlite3
from pathlib import Path
import pandas as pd

HERE = Path(__file__).parent
DB = HERE / "../phase-1-intelligence-layer/data/amr.db"

_MIC_RE = re.compile(r"MIC\s*[=:≤≥<>]?\s*[\d\.]+", re.I)

# Canonical (species, genus) pairs for Phase 1 pathogens
_PATHOGENS = {
    "Acinetobacter":        ("Acinetobacter baumannii", "Acinetobacter"),
    "Neisseria gonorrhoeae":("Neisseria gonorrhoeae",   "Neisseria"),
    "Escherichia coli":     ("Escherichia coli",        "Escherichia"),
    "Salmonella":           ("Salmonella",               "Salmonella"),
    "Klebsiella pneumoniae":("Klebsiella pneumoniae",   "Klebsiella"),
    "Staphylococcus aureus":("Staphylococcus aureus",   "Staphylococcus"),
    "Streptococcus pneumoniae":("Streptococcus pneumoniae","Streptococcus"),
}


def get_alerts(conn: sqlite3.Connection, min_pct: float) -> list[dict]:
    max_year = conn.execute("SELECT MAX(year) FROM resistance").fetchone()[0]
    if not max_year:
        return []
    min_year = max_year - 2
    cur = conn.execute("""
        SELECT pathogen, antibiotic,
               SUM(resistant_count)  AS total_resistant,
               SUM(total_isolates)   AS total_isolates,
               COUNT(DISTINCT country) AS country_count
        FROM resistance
        WHERE total_isolates >= 100
          AND year >= ?
        GROUP BY pathogen, antibiotic
        HAVING total_isolates > 0
        ORDER BY (CAST(total_resistant AS REAL) / total_isolates) DESC
    """, (min_year,))
    alerts: list[dict] = []
    for row in cur.fetchall():
        pct = row[2] / row[3] * 100.0 if row[3] > 0 else 0.0
        if pct >= min_pct:
            alerts.append({"pathogen": row[0], "antibiotic": row[1],
                           "weighted_pct": round(pct, 1),
                           "total_isolates": row[3],
                           "country_count": row[4]})
    return alerts


def peptide_coverage(pep_df: pd.DataFrame, species: str, genus: str) -> tuple[int, int, int, int]:
    s_lo = species.lower()
    g_lo = genus.lower()
    s_ids: set[str] = set()
    g_ids: set[str] = set()
    s_mic: set[str] = set()
    g_mic: set[str] = set()
    for _, row in pep_df.iterrows():
        to = row["target_organisms"]
        if not isinstance(to, str) or to in ("[]", "null", ""):
            continue
        to_lo = to.lower()
        has_mic = bool(_MIC_RE.search(to))
        if s_lo in to_lo:
            s_ids.add(row["id"])
            if has_mic:
                s_mic.add(row["id"])
        if g_lo in to_lo:
            g_ids.add(row["id"])
            if has_mic:
                g_mic.add(row["id"])
    return len(s_ids), len(s_mic), len(g_ids), len(g_mic)


def build_coverage(conn: sqlite3.Connection, min_pct: float) -> pd.DataFrame:
    alerts = get_alerts(conn, min_pct)
    from collections import defaultdict
    by_path: dict[str, list[dict]] = defaultdict(list)
    for a in alerts:
        by_path[a["pathogen"]].append(a)

    pep_df = pd.read_sql(
        "SELECT id, target_organisms FROM molecules WHERE mol_type='peptide'", conn
    )

    rows = []
    for pathogen, ab_list in by_path.items():
        species, genus = _PATHOGENS.get(pathogen, (pathogen, pathogen.split()[0]))
        sc, sm, gc, gm = peptide_coverage(pep_df, species, genus)
        ab_str = "; ".join(
            f"{a['antibiotic']} {a['weighted_pct']}% ({a['total_isolates']:,} iso)"
            for a in ab_list
        )
        rows.append({
            "pathogen":               pathogen,
            "triggering_antibiotics": ab_str,
            "species":                species,
            "species_peptide_count":  sc,
            "species_with_mic":       sm,
            "genus":                  genus,
            "genus_peptide_count":    gc,
            "genus_with_mic":         gm,
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--min-pct", type=float, default=25.0,
                        help="resistance threshold (default 25.0)")
    parser.add_argument("--out", default="data/peptide_coverage.csv",
                        help="output CSV path (default data/peptide_coverage.csv)")
    args = parser.parse_args()

    conn = sqlite3.connect(DB)
    df = build_coverage(conn, args.min_pct)
    conn.close()

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"Written {len(df)} rows to {out}")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()

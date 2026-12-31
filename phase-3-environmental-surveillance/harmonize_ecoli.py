"""
Harmonize EFSA/ECDC EU Summary Report on AMR 2023-2024 Annex C (Indicator E. coli).

NOTE — Annex C contains data for food-producing animals (live; sheets T.1–T.4)
and meat at Border Control Posts (food; sheets T.5–T.8). No human E. coli
resistance annex exists in this publication. See README.md Limitations.

Input:  data/raw/Annex_C_Ecoli_animals.xlsm
Output: data/ecoli_harmonized.csv

Columns: same schema as data/salmonella_harmonized.csv
  source_type        animal | food
  host_or_matrix     pigs | calves | broilers | turkeys |
                     pig meat | bovine meat | broiler meat | turkey meat
  country            as reported; aggregate rows (Total*, Median*) also present
  year               extracted from TOC table legend (2023 or 2024 per sheet)
  pathogen           "E. coli (indicator)"
  serovar            "indicator" (no serovar breakdown in Annex C)
  is_overall         True for all rows (single indicator strain category)
  antibiotic         original column header stem, e.g. "GEN"
  antibiotic_std     standardized lowercase name (same mapping as harmonize.py A2_STD)
  n_tested           N column value
  n_resistant        round(n_tested * percent_resistant / 100)
  percent_resistant  as reported
  level              "country" or "aggregate"
  low_n              True when n_tested < 30
  source_file        filename
  sheet              sheet name within workbook

Rows with non-numeric N or percent are dropped.
CS (complete susceptibility) and MDR columns are excluded: they are composites,
not single-drug resistance metrics.
"""

import os
import re
import openpyxl
import pandas as pd

RAW_DIR = "data/raw"
SRC_FILE = "Annex_C_Ecoli_animals.xlsm"
OUT_CSV = "data/ecoli_harmonized.csv"

# Reuses the same 3-letter abbreviation mapping as harmonize.py A2_STD
ABX_STD = {
    "GEN": "gentamicin",
    "AMK": "amikacin",
    "CHL": "chloramphenicol",
    "AMP": "ampicillin",
    "CTX": "cefotaxime",
    "CAZ": "ceftazidime",
    "MEM": "meropenem",
    "TGC": "tigecycline",
    "NAL": "nalidixic acid",
    "CIP": "ciprofloxacin",
    "AZM": "azithromycin",
    "COL": "colistin",
    "SMX": "sulfamethoxazole",
    "TMP": "trimethoprim",
    "TET": "tetracycline",
    # "CS"  → excluded: complete susceptibility composite
    # "MDR" → excluded: multidrug resistance composite
    # "Resistance to both CIP/CTX..." → excluded: co-resistance metric
}

# Maps sheet name prefix → (source_type, host_or_matrix)
SHEET_META = {
    "T. 1. Pigs E. coli":          ("animal", "pigs"),
    "T. 2. Calves E. coli":         ("animal", "calves"),
    "T. 2. Cattle <1y E. coli":     ("animal", "calves"),
    "T. 3. Broilers E. coli":       ("animal", "broilers"),
    "T. 4. Turkey E. coli":         ("animal", "turkeys"),
    "T. 5. Pig meat BCP E. coli":   ("food",   "pig meat"),
    "T. 6. Bovine meat BCP E. coli":("food",   "bovine meat"),
    "T. 7. Broiler meat BCP E. coli":("food",  "broiler meat"),
    "T. 8. Turkey meat BCP E. coli":("food",   "turkey meat"),
}

# The calves sheet tab is named "T. 2. Calves E. coli" but the TOC row calls it
# "T. 2. Cattle <1y E. coli". This alias map resolves the key mismatch so the
# TOC-stated year (2023) is found for the calves tab.
TOC_TAB_ALIASES = {
    "T. 2. Calves E. coli": "T. 2. Cattle <1y E. coli",
}


def is_numeric(v):
    return isinstance(v, (int, float))


def to_float(v):
    """Return float from numeric or numeric-string; None on failure."""
    if isinstance(v, (int, float)):
        return float(v)
    if isinstance(v, str):
        try:
            return float(v)
        except ValueError:
            return None
    return None


def clean_country(raw):
    return re.sub(r"\s*\([a-z]\)\s*$", "", str(raw)).strip()


def parse_toc_years(wb):
    # Sheet names in this xlsm file are stored with surrounding single quotes.
    toc_name = next(s for s in wb.sheetnames if "Table of Contents" in s)
    ws = wb[toc_name]
    sheet_year = {}
    for row in ws.iter_rows(values_only=True):
        if not row[1]:
            continue
        years = re.findall(r"\b(20\d{2})\b", str(row[2] or ""))
        # Strip surrounding single quotes from sheet name keys
        key = str(row[1]).strip("'")
        sheet_year[key] = int(years[-1]) if years else None
    return sheet_year


def parse_sheet(ws, source_type, host_or_matrix, year, fname, sname):
    rows = []
    data = list(ws.iter_rows(values_only=True))
    if not data:
        return rows

    headers = [str(h) if h is not None else "" for h in data[0]]

    n_col = None
    abx_cols = {}
    for ci, h in enumerate(headers):
        if h == "N":
            n_col = ci
        elif h.endswith("(%)"):
            stem = h[:-4].strip()
            if stem in ABX_STD:
                abx_cols[ci] = (stem, ABX_STD[stem])

    if n_col is None:
        return rows

    for row in data[1:]:
        country_raw = row[0]
        if not isinstance(country_raw, str):
            continue
        country = clean_country(country_raw)
        if not country:
            continue

        n_val = row[n_col]
        if not is_numeric(n_val):
            continue
        n_tested = int(n_val)

        level = (
            "aggregate"
            if re.match(r"^(Total|Median)\b", country, re.IGNORECASE)
            else "country"
        )

        for ci, (abx_orig, abx_std) in abx_cols.items():
            pct_res = to_float(row[ci])
            if pct_res is None:
                continue
            rows.append({
                "source_type":       source_type,
                "host_or_matrix":    host_or_matrix,
                "country":           country,
                "year":              year,
                "pathogen":          "E. coli (indicator)",
                "serovar":           "indicator",
                "is_overall":        True,
                "antibiotic":        abx_orig,
                "antibiotic_std":    abx_std,
                "n_tested":          n_tested,
                "n_resistant":       round(n_tested * pct_res / 100),
                "percent_resistant": pct_res,
                "level":             level,
                "low_n":             n_tested < 30,
                "source_file":       fname,
                "sheet":             sname,
            })
    return rows


def print_abx_mapping(df):
    mapping = (
        df[["antibiotic", "antibiotic_std"]]
        .drop_duplicates()
        .sort_values(["antibiotic_std", "antibiotic"])
        .reset_index(drop=True)
    )
    print("\n── Antibiotic mapping (antibiotic → antibiotic_std) ─────────────────")
    for _, r in mapping.iterrows():
        print(f"  {r['antibiotic']:<10}  →  {r['antibiotic_std']}")
    print("  [excluded] CS  →  complete susceptibility composite")
    print("  [excluded] MDR →  multidrug resistance composite")
    unmapped = df[df["antibiotic_std"].isna()]["antibiotic"].unique()
    if len(unmapped):
        print(f"\n  UNMAPPED ({len(unmapped)}): {list(unmapped)}")
    else:
        print("\n  Unmapped: none")


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)

    wb = openpyxl.load_workbook(
        os.path.join(RAW_DIR, SRC_FILE),
        data_only=True, keep_vba=True,
    )

    sheet_year = parse_toc_years(wb)

    all_rows = []
    for sname in wb.sheetnames:
        # Sheet names in this xlsm are stored with surrounding single quotes.
        sname_key = sname.strip("'")
        meta = SHEET_META.get(sname_key)
        if meta is None:
            continue
        source_type, host_or_matrix = meta
        year = sheet_year.get(sname_key) or sheet_year.get(TOC_TAB_ALIASES.get(sname_key, ""))
        rows = parse_sheet(
            wb[sname], source_type, host_or_matrix, year, SRC_FILE, sname
        )
        all_rows.extend(rows)

    df = pd.DataFrame(all_rows, columns=[
        "source_type", "host_or_matrix", "country", "year", "pathogen",
        "serovar", "is_overall", "antibiotic", "antibiotic_std", "n_tested",
        "n_resistant", "percent_resistant", "level", "low_n", "source_file", "sheet",
    ])

    df["year"] = df["year"].astype(int)
    df.to_csv(OUT_CSV, index=False)
    print(f"Wrote {len(df):,} rows → {OUT_CSV}")

    print_abx_mapping(df)

    print("\n── Rows per source_type × level ─────────────────────────────────────")
    print(df.groupby(["source_type", "level"]).size().to_string())

    print("\n── Rows per host_or_matrix × year ───────────────────────────────────")
    print(df.groupby(["host_or_matrix", "year"]).size().to_string())

    KEY = ["source_type", "host_or_matrix", "country", "year", "antibiotic_std"]
    dups = df[df.duplicated(KEY, keep=False)]
    print(f"\n── Duplicate key check on ({', '.join(KEY)}) ──")
    if dups.empty:
        print("  0 duplicates ✓")
    else:
        print(f"  {len(dups)} duplicate rows! Examples:")
        print(dups[KEY + ["sheet", "percent_resistant"]].head(10).to_string())


if __name__ == "__main__":
    main()

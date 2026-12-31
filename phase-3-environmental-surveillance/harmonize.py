"""
Harmonize EFSA/ECDC EU Summary Report on AMR 2023-2024 Salmonella annexes.

NOTE — Annex A.3 (Salmonella in food) is PDF only on both Zenodo
(zenodo.org/records/17950222) and the ECDC publication page. No
machine-readable food data exists; source_type "food" is not produced.

Inputs:  data/raw/Annex_A1_Salmonella_humans.xlsx  (humans, 2024)
         data/raw/Annex_A2_Salmonella_animals.xlsm  (food-producing animals, 2023)
Output:  data/salmonella_harmonized.csv

Columns:
  source_type        human | animal
  host_or_matrix     human | pigs | cattle | broilers | laying hens | turkeys
  country            as reported; aggregate rows (Total*, Median*) also present
  year               from title row (A.1) or TOC description (A.2)
  pathogen           full name, e.g. "Salmonella spp.", "S. Enteritidis"
  serovar            short label: "spp." (overall) or "S. Enteritidis" etc.
  is_overall         True only for the Salmonella spp. overall sheets
  antibiotic         original wording from workbook (unchanged)
  antibiotic_std     standardized lowercase name; footnote markers stripped
  n_tested           number of isolates tested
  n_resistant        computed: round(n_tested * percent_resistant / 100)
  percent_resistant  as reported in workbook
  level              "country" or "aggregate" (Total*/Median* rows)
  low_n              True when n_tested < 30
  source_file        filename
  sheet              sheet name within workbook

Rows with '-' (not reported) or 'NA' (n < 10, non-numeric percent) are dropped.
n_resistant is derived from percent_resistant; it is not read from the workbook.
"""

import os
import re
import openpyxl
import pandas as pd

RAW_DIR = "data/raw"
OUT_CSV = "data/salmonella_harmonized.csv"

# ── Antibiotic standardization ────────────────────────────────────────────────
# A.1 uses full drug names; footnote marker "(a)" in "Ciprofloxacin/ pefloxacin(a)"
# is stripped. A.2 uses 3-letter column stems (from "GEN (%)") → same std names.

A1_STD = {
    "Gentamicin":                   "gentamicin",
    "Chloramphenicol":              "chloramphenicol",
    "Ampicillin":                   "ampicillin",
    "Cefotaxime":                   "cefotaxime",
    "Ceftazidime":                  "ceftazidime",
    "Meropenem":                    "meropenem",
    "Tigecycline":                  "tigecycline",
    "Nalidixic acid":               "nalidixic acid",
    "Ciprofloxacin/ pefloxacin(a)": "ciprofloxacin",  # (a) = footnote marker
    "Azithromycin":                 "azithromycin",
    "Colistin":                     "colistin",
    "Sulfamethoxazole":             "sulfamethoxazole",
    "Trimethoprim":                 "trimethoprim",
    "Co-trimoxazole":               "co-trimoxazole",
    "Tetracycline":                 "tetracycline",
    # "Combined  CIP+CTX" → excluded: co-resistance metric, not a single drug
}

# AMK = amikacin: standard 3-letter abbreviation; only second aminoglycoside here
A2_STD = {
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
}

# ── Sheet / host / serovar mappings ───────────────────────────────────────────

A1_SHEET_PATHOGEN = {
    "Hum Salm spp.":      "Salmonella spp.",
    "Hum S. Enter":       "S. Enteritidis",
    "Hum S. Typhim":      "S. Typhimurium",
    "Hum mono S. Typhim": "monophasic S. Typhimurium 1,4,[5],12:i:-",
    "Hum S. Infan":       "S. Infantis",
    "Hum S. Kenty":       "S. Kentucky",
    "Hum S. Derby":       "S. Derby",
}

# Longest prefixes first to prevent "Laying" matching before "Laying hens"
A2_HOSTS = [
    ("Laying hens", "laying hens"),
    ("Broilers",    "broilers"),
    ("Cattle",      "cattle"),
    ("Turkeys",     "turkeys"),
    ("Pigs",        "pigs"),
]

A2_SUFFIX_PATHOGEN = {
    "Salmonella spp.": "Salmonella spp.",
    "S. Derby":        "S. Derby",
    "S. Typhimurium":  "S. Typhimurium",
    "S. monophasic":   "monophasic S. Typhimurium 1,4,[5],12:i:-",
    "S. Infantis":     "S. Infantis",
    "S. Kentucky":     "S. Kentucky",
    "S. Enteritidis":  "S. Enteritidis",
}


def serovar_from_pathogen(pathogen):
    return "spp." if pathogen == "Salmonella spp." else pathogen


def clean_country(raw):
    return re.sub(r"\s*\([a-z]\)\s*$", "", str(raw)).strip()


def is_numeric(v):
    return isinstance(v, (int, float))


def parse_a1(wb, fname):
    rows = []
    for sname, pathogen in A1_SHEET_PATHOGEN.items():
        ws = wb[sname]
        data = list(ws.iter_rows(values_only=True))

        # Row 0: title containing year
        title = str(data[0][0] or "")
        m = re.search(r"\b(20\d{2})\b", title)
        year = int(m.group(1)) if m else None

        # Row 1: antibiotic names (every other column starting at 1)
        abx_cols = {}  # col_index_of_N → (antibiotic_original, antibiotic_std)
        for ci, val in enumerate(data[1]):
            if val in A1_STD:
                abx_cols[ci] = (val, A1_STD[val])

        serovar = serovar_from_pathogen(pathogen)

        # Row 2: Country / N / % Res headers (structural)
        # Rows 3+: data
        for row in data[3:]:
            country_raw = row[0]
            if not isinstance(country_raw, str):
                continue
            country = clean_country(country_raw)
            if not country:
                continue

            for ci, (abx_orig, abx_std) in abx_cols.items():
                n_val = row[ci]
                pct_val = row[ci + 1]
                if not is_numeric(n_val) or not is_numeric(pct_val):
                    continue
                n_tested = int(n_val)
                pct_res = float(pct_val)
                rows.append({
                    "source_type":       "human",
                    "host_or_matrix":    "human",
                    "country":           country,
                    "year":              year,
                    "pathogen":          pathogen,
                    "serovar":           serovar,
                    "antibiotic":        abx_orig,
                    "antibiotic_std":    abx_std,
                    "n_tested":          n_tested,
                    "n_resistant":       round(n_tested * pct_res / 100),
                    "percent_resistant": pct_res,
                    "source_file":       fname,
                    "sheet":             sname,
                })
    return rows


def parse_a2(wb, fname):
    # Read TOC to map sheet name → year
    toc_ws = wb["Table of Contents"]
    sheet_year = {}
    for row in toc_ws.iter_rows(values_only=True):
        if not row[1]:
            continue
        years = re.findall(r"\b(20\d{2})\b", str(row[2] or ""))
        sheet_year[str(row[1])] = int(years[-1]) if years else None

    skip_prefixes = ("Table of Contents", "ESBL", "WGS")

    rows = []
    for sname in wb.sheetnames:
        ss = sname.strip()
        if any(ss.startswith(p) for p in skip_prefixes):
            continue

        host = pathogen = None
        for prefix, host_label in A2_HOSTS:
            if ss.startswith(prefix):
                host = host_label
                suffix = ss[len(prefix):].strip()
                pathogen = A2_SUFFIX_PATHOGEN.get(suffix, suffix)
                break
        if host is None:
            continue

        serovar = serovar_from_pathogen(pathogen)
        year = sheet_year.get(sname)
        ws = wb[sname]
        data = list(ws.iter_rows(values_only=True))
        if not data:
            continue

        headers = [str(h) if h is not None else "" for h in data[0]]

        n_col = None
        abx_cols = {}
        for ci, h in enumerate(headers):
            if h == "N":
                n_col = ci
            elif h.endswith("(%)"):
                stem = h[:-4].strip()  # "GEN (%)" → "GEN"
                if stem in A2_STD:
                    abx_cols[ci] = (h, A2_STD[stem])
                # CS (%), MDR (%): not in A2_STD → silently skipped

        if n_col is None:
            continue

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

            for ci, (abx_orig, abx_std) in abx_cols.items():
                pct_val = row[ci]
                if not is_numeric(pct_val):
                    continue
                pct_res = float(pct_val)
                rows.append({
                    "source_type":       "animal",
                    "host_or_matrix":    host,
                    "country":           country,
                    "year":              year,
                    "pathogen":          pathogen,
                    "serovar":           serovar,
                    "antibiotic":        abx_orig,
                    "antibiotic_std":    abx_std,
                    "n_tested":          n_tested,
                    "n_resistant":       round(n_tested * pct_res / 100),
                    "percent_resistant": pct_res,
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
        note = "  ← footnote marker stripped" if "(a)" in r["antibiotic"] else ""
        print(f"  {r['antibiotic']:<45}  →  {r['antibiotic_std']}{note}")
    print("  [excluded] Combined  CIP+CTX              →  co-resistance metric")
    print("  [excluded] CS (%)                          →  complete susceptibility composite")
    print("  [excluded] MDR (%)                         →  multidrug resistance composite")
    unmapped = df[df["antibiotic_std"].isna()]["antibiotic"].unique()
    if len(unmapped):
        print(f"\n  UNMAPPED ({len(unmapped)}): {list(unmapped)}")
    else:
        print("\n  Unmapped: none")


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)

    wb_a1 = openpyxl.load_workbook(
        os.path.join(RAW_DIR, "Annex_A1_Salmonella_humans.xlsx"), data_only=True
    )
    wb_a2 = openpyxl.load_workbook(
        os.path.join(RAW_DIR, "Annex_A2_Salmonella_animals.xlsm"),
        data_only=True, keep_vba=True,
    )

    rows = parse_a1(wb_a1, "Annex_A1_Salmonella_humans.xlsx")
    rows += parse_a2(wb_a2, "Annex_A2_Salmonella_animals.xlsm")

    df = pd.DataFrame(rows, columns=[
        "source_type", "host_or_matrix", "country", "year", "pathogen",
        "serovar", "antibiotic", "antibiotic_std", "n_tested", "n_resistant",
        "percent_resistant", "source_file", "sheet",
    ])

    # Derived columns
    df["is_overall"] = df["serovar"] == "spp."
    df["level"] = df["country"].apply(
        lambda c: "aggregate"
        if re.match(r"^(Total|Median)\b", c, re.IGNORECASE)
        else "country"
    )
    df["low_n"] = df["n_tested"] < 30

    df = df[[
        "source_type", "host_or_matrix", "country", "year", "pathogen",
        "serovar", "is_overall", "antibiotic", "antibiotic_std", "n_tested",
        "n_resistant", "percent_resistant", "level", "low_n", "source_file", "sheet",
    ]]

    df.to_csv(OUT_CSV, index=False)
    print(f"Wrote {len(df):,} rows → {OUT_CSV}")

    print_abx_mapping(df)

    # Rows per source_type × level
    print("\n── Rows per source_type × level ─────────────────────────────────────")
    print(df.groupby(["source_type", "level"]).size().to_string())

    # Duplicate key check
    KEY = ["source_type", "host_or_matrix", "serovar", "country", "year", "antibiotic_std"]
    dups = df[df.duplicated(KEY, keep=False)]
    print(f"\n── Duplicate key check on ({', '.join(KEY)}) ──")
    if dups.empty:
        print("  0 duplicates ✓")
    else:
        print(f"  {len(dups)} duplicate rows! Examples:")
        print(dups[KEY + ["sheet", "percent_resistant"]].head(10).to_string())

    # Countries per source_type (level=country only)
    print("\n── Countries per source_type (level=country only) ───────────────────")
    for st, grp in df[df["level"] == "country"].groupby("source_type"):
        countries = sorted(grp["country"].unique())
        print(f"  {st} ({len(countries)}): {', '.join(countries)}")


if __name__ == "__main__":
    main()

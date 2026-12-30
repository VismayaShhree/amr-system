"""
Harmonize EFSA/ECDC EU Summary Report on AMR 2023-2024 Salmonella annexes.

Inputs:  data/raw/Annex_A1_Salmonella_humans.xlsx
         data/raw/Annex_A2_Salmonella_animals.xlsm
Output:  data/salmonella_harmonized.csv

Columns: source_type, host_or_matrix, country, year, pathogen, antibiotic,
         n_tested, n_resistant, percent_resistant, source_file, sheet,
         antibiotic_std

n_resistant is computed: round(n_tested * percent_resistant / 100).
Rows with '-' (not reported) or 'NA' (n < 10) are dropped.
"""

import os
import re
import openpyxl
import pandas as pd

RAW_DIR = "data/raw"
OUT_CSV = "data/salmonella_harmonized.csv"

# A.1 full antibiotic names → standardized
A1_STD = {
    "Gentamicin": "gentamicin",
    "Chloramphenicol": "chloramphenicol",
    "Ampicillin": "ampicillin",
    "Cefotaxime": "cefotaxime",
    "Ceftazidime": "ceftazidime",
    "Meropenem": "meropenem",
    "Tigecycline": "tigecycline",
    "Nalidixic acid": "nalidixic acid",
    "Ciprofloxacin/ pefloxacin(a)": "ciprofloxacin",
    "Azithromycin": "azithromycin",
    "Colistin": "colistin",
    "Sulfamethoxazole": "sulfamethoxazole",
    "Trimethoprim": "trimethoprim",
    "Co-trimoxazole": "co-trimoxazole",
    "Tetracycline": "tetracycline",
    # "Combined  CIP+CTX" is a co-resistance metric, not a single drug: omitted
}

# A.2 abbreviated column stems (without " (%)") → standardized
# AMK = Amikacin: standard clinical abbreviation; only second aminoglycoside in this panel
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
    # CS = complete susceptibility, MDR = multidrug resistance: composite metrics, omitted
}

# A.1 sheet name → pathogen label
A1_SHEET_PATHOGEN = {
    "Hum Salm spp.": "Salmonella spp.",
    "Hum S. Enter": "S. Enteritidis",
    "Hum S. Typhim": "S. Typhimurium",
    "Hum mono S. Typhim": "monophasic S. Typhimurium 1,4,[5],12:i:-",
    "Hum S. Infan": "S. Infantis",
    "Hum S. Kenty": "S. Kentucky",
    "Hum S. Derby": "S. Derby",
}

# A.2 host prefixes (longest first to avoid 'Laying' matching before 'Laying hens')
A2_HOSTS = [
    ("Laying hens", "laying hens"),
    ("Broilers", "broilers"),
    ("Cattle", "cattle"),
    ("Turkeys", "turkeys"),
    ("Pigs", "pigs"),
]

# A.2 pathogen suffix → label
A2_SUFFIX_PATHOGEN = {
    "Salmonella spp.": "Salmonella spp.",
    "S. Derby": "S. Derby",
    "S. Typhimurium": "S. Typhimurium",
    "S. monophasic": "monophasic S. Typhimurium 1,4,[5],12:i:-",
    "S. Infantis": "S. Infantis",
    "S. Kentucky": "S. Kentucky",
    "S. Enteritidis": "S. Enteritidis",
}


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

        # Row 1: antibiotic names at every other column starting from 1
        abx_row = data[1]
        abx_cols = {}  # col_index_of_N -> (antibiotic_original, antibiotic_std)
        for ci, val in enumerate(abx_row):
            if val in A1_STD:
                abx_cols[ci] = (val, A1_STD[val])

        # Row 2: Country / N / % Res headers (structural, not read)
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
                n_resistant = round(n_tested * pct_res / 100)
                rows.append({
                    "source_type": "human",
                    "host_or_matrix": "human",
                    "country": country,
                    "year": year,
                    "pathogen": pathogen,
                    "antibiotic": abx_orig,
                    "n_tested": n_tested,
                    "n_resistant": n_resistant,
                    "percent_resistant": pct_res,
                    "source_file": fname,
                    "sheet": sname,
                    "antibiotic_std": abx_std,
                })
    return rows


def parse_a2(wb, fname):
    # Read TOC to map sheet name -> year
    toc_ws = wb["Table of Contents"]
    toc_data = list(toc_ws.iter_rows(values_only=True))
    sheet_year = {}
    for row in toc_data[1:]:
        if not row[1]:
            continue
        sname = str(row[1])
        desc = str(row[2] or "")
        years = re.findall(r"\b(20\d{2})\b", desc)
        sheet_year[sname] = int(years[-1]) if years else None

    skip_prefixes = ("Table of Contents", "ESBL", "WGS")

    rows = []
    for sname in wb.sheetnames:
        sname_stripped = sname.strip()
        if any(sname_stripped.startswith(p) for p in skip_prefixes):
            continue

        # Identify host and pathogen from sheet name
        host = None
        pathogen = None
        for prefix, host_label in A2_HOSTS:
            if sname_stripped.startswith(prefix):
                host = host_label
                suffix = sname_stripped[len(prefix):].strip()
                pathogen = A2_SUFFIX_PATHOGEN.get(suffix, suffix)
                break
        if host is None:
            continue

        year = sheet_year.get(sname)
        ws = wb[sname]
        data = list(ws.iter_rows(values_only=True))
        if not data:
            continue

        # Row 0: headers
        headers = [str(h) if h is not None else "" for h in data[0]]

        n_col = None
        abx_cols = {}  # col_index -> (antibiotic_original, antibiotic_std)
        for ci, h in enumerate(headers):
            if h == "N":
                n_col = ci
            elif h.endswith("(%)"):
                stem = h[:-4].strip()  # "GEN (%)" -> "GEN"
                if stem in A2_STD:
                    abx_cols[ci] = (h, A2_STD[stem])
                # CS (%), MDR (%): stems not in A2_STD -> silently skipped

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
                n_resistant = round(n_tested * pct_res / 100)
                rows.append({
                    "source_type": "animal",
                    "host_or_matrix": host,
                    "country": country,
                    "year": year,
                    "pathogen": pathogen,
                    "antibiotic": abx_orig,
                    "n_tested": n_tested,
                    "n_resistant": n_resistant,
                    "percent_resistant": pct_res,
                    "source_file": fname,
                    "sheet": sname,
                    "antibiotic_std": abx_std,
                })
    return rows


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)

    wb_a1 = openpyxl.load_workbook(
        os.path.join(RAW_DIR, "Annex_A1_Salmonella_humans.xlsx"), data_only=True
    )
    rows_a1 = parse_a1(wb_a1, "Annex_A1_Salmonella_humans.xlsx")

    wb_a2 = openpyxl.load_workbook(
        os.path.join(RAW_DIR, "Annex_A2_Salmonella_animals.xlsm"),
        data_only=True, keep_vba=True,
    )
    rows_a2 = parse_a2(wb_a2, "Annex_A2_Salmonella_animals.xlsm")

    df = pd.DataFrame(
        rows_a1 + rows_a2,
        columns=[
            "source_type", "host_or_matrix", "country", "year", "pathogen",
            "antibiotic", "n_tested", "n_resistant", "percent_resistant",
            "source_file", "sheet", "antibiotic_std",
        ],
    )
    df.to_csv(OUT_CSV, index=False)
    print(f"Wrote {len(df):,} rows -> {OUT_CSV}")
    print("\nRow counts per source_type:")
    print(df.groupby("source_type").size().to_string())
    print("\nCountries per source_type:")
    for st, grp in df.groupby("source_type"):
        countries = sorted(grp["country"].unique())
        print(f"  {st} ({len(countries)}): {', '.join(countries)}")


if __name__ == "__main__":
    main()

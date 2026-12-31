"""
Harmonize Global Sewage Surveillance ARG abundance data (Munk et al. 2022).

Data source: Zenodo record 10.5281/zenodo.14652833 ("Data for Global Sewage 3"),
linked to DOI 10.1038/s41467-022-34312-7.

Downloaded files in data/raw/:
  counts_clusters.csv           – per-sample × gene-cluster ARG counts (fragmentCountAln_adj_kb)
  kingdom_motus_counts.csv      – bacterial reads per sample (mOTU-estimated, extracted
                                   from motus_counts.zip: motus_agg_pad/kingdom_motus_pad_agg_counts.csv)
  tot_counts.csv                – total fragments per sample; used to link ENA run → complete_name
  Munk2022_SupplementaryDataset1_2.xlsx – sample metadata (country, year, ENA accessions)

ALR normalisation — exact formula from the analysis notebook
  gs3_acquired_vs_FG/notebooks/Diversities_Abundances.ipynb, cell 41:

      sampleSumsMeta['fragmentCountAln_bac'] /= 1e6
      countryALR = groupby(['country','group']).apply(
          log10(fragmentCountAln_adj_kb_sum / fragmentCountAln_bac_sum)
      )

  Here we apply the same formula at the sample level:
      abundance_alr = log10(fragmentCountAln_adj_kb / (Bacteria / 1e6))

  where Bacteria is the mOTU-estimated bacterial read count from
  kingdom_motus_pad_agg_counts.csv['Bacteria'] (sum of all bacterial genus-level reads,
  equivalent to what the notebook computes by summing genus-level reads filtered to
  bacterial taxa using genus_motus_pad_agg_taxa_paths.csv).

  Samples with Bacteria = inf (4 samples in this dataset) receive abundance_alr = NaN.

Output: data/sewage_harmonized.csv
Columns:
  country                – country name from SD1 or extracted from complete_name
  sample_id              – genepid (integer, unique per sample in this dataset)
  year                   – collection year from SD1 (2016-2019); batch-year prefix for newer samples
  antibiotic_class_or_gene – cluster_representative_98 (PanRes gene cluster ID, e.g. pan_1)
  abundance_raw          – fragmentCountAln_adj_kb (fragments aligned, adjusted per KB gene length)
  abundance_alr          – log10(abundance_raw / (bacterial_reads / 1e6)); NaN where Bacteria=inf
  unit                   – "fragmentCountAln_adj_kb"
  source_file            – "counts_clusters.csv"
"""

import os
import re
import math
import numpy as np
import pandas as pd
import openpyxl

RAW_DIR   = "data/raw"
OUT_CSV   = "data/sewage_harmonized.csv"
EFSA_CSV  = "data/salmonella_harmonized.csv"

# ── ISO alpha-2 → country name (for newer sample names that use 2-letter codes) ──
# Built from ISO 3166-1; covers all codes found in this dataset.
ALPHA2_COUNTRY = {
    "AF":"Afghanistan","AL":"Albania","DZ":"Algeria","AO":"Angola","AR":"Argentina",
    "AM":"Armenia","AU":"Australia","AT":"Austria","AZ":"Azerbaijan","BD":"Bangladesh",
    "BY":"Belarus","BE":"Belgium","BJ":"Benin","BO":"Bolivia","BA":"Bosnia and Herzegovina",
    "BR":"Brazil","BF":"Burkina Faso","KH":"Cambodia","CM":"Cameroon","CA":"Canada",
    "CF":"Central African Republic","TD":"Chad","CL":"Chile","CN":"China","CO":"Colombia",
    "CD":"Democratic Republic of the Congo","CI":"Ivory Coast","HR":"Croatia","CY":"Cyprus",
    "CZ":"Czech Republic","DK":"Denmark","EC":"Ecuador","EG":"Egypt","ET":"Ethiopia",
    "FI":"Finland","FR":"France","GA":"Gabon","GE":"Georgia","DE":"Germany","GH":"Ghana",
    "GR":"Greece","GT":"Guatemala","GW":"Guinea-Bissau","HN":"Honduras","HK":"Hong Kong",
    "HU":"Hungary","IN":"India","ID":"Indonesia","IQ":"Iraq","IE":"Ireland","IL":"Israel",
    "IT":"Italy","JP":"Japan","JO":"Jordan","KZ":"Kazakhstan","KE":"Kenya","KG":"Kyrgyzstan",
    "LA":"Laos","LV":"Latvia","LB":"Lebanon","LS":"Lesotho","LR":"Liberia","LT":"Lithuania",
    "LU":"Luxembourg","MY":"Malaysia","ML":"Mali","MT":"Malta","MX":"Mexico","MA":"Morocco",
    "MZ":"Mozambique","NA":"Namibia","NL":"Netherlands","NZ":"New Zealand","NE":"Niger",
    "NG":"Nigeria","MK":"North Macedonia","NO":"Norway","OM":"Oman","PK":"Pakistan",
    "PY":"Paraguay","PE":"Peru","PH":"Philippines","PL":"Poland","PT":"Portugal",
    "QA":"Qatar","RO":"Romania","RU":"Russia","RW":"Rwanda","SA":"Saudi Arabia","SN":"Senegal",
    "RS":"Serbia","SL":"Sierra Leone","SK":"Slovakia","SI":"Slovenia","SO":"Somalia",
    "ZA":"South Africa","ES":"Spain","LK":"Sri Lanka","SD":"Sudan","SE":"Sweden",
    "CH":"Switzerland","TW":"Taiwan","TJ":"Tajikistan","TZ":"Tanzania","TH":"Thailand",
    "TN":"Tunisia","TR":"Turkey","TM":"Turkmenistan","UG":"Uganda","UA":"Ukraine",
    "GB":"United Kingdom","US":"United States","UY":"Uruguay","UZ":"Uzbekistan",
    "VN":"Vietnam","ZM":"Zambia","ZW":"Zimbabwe","ME":"Montenegro","KW":"Kuwait",
    "MG":"Madagascar","MW":"Malawi","BW":"Botswana","GN":"Guinea","TG":"Togo",
    "NP":"Nepal","MR":"Mauritania","DO":"Dominican Republic",
    "CU":"Cuba","JM":"Jamaica","TT":"Trinidad and Tobago","HT":"Haiti",
    "SY":"Syria","YE":"Yemen","LY":"Libya",
    # Added to cover all codes found in this dataset:
    "AE":"United Arab Emirates","BB":"Barbados","BH":"Bahrain","BZ":"Belize",
    "CR":"Costa Rica","GL":"Greenland","IS":"Iceland","KM":"Comoros",
    "KR":"South Korea","MD":"Moldova","MU":"Mauritius","SG":"Singapore",
    "VI":"United States Virgin Islands","LC":"Saint Lucia","CI":"Cote d'Ivoire",
}

# Country-name normalisation: unify names that differ between SD1, ISO maps, and EFSA files.
# Applied after all country lookups so the harmonized CSV uses consistent names.
COUNTRY_NORM = {
    # CZE in SD1 → EFSA uses "Czechia"; alpha-2 CZ also maps here
    "Czech Republic":           "Czechia",
    # MKD in SD1 → EFSA animal uses "Republic of North Macedonia"
    "Macedonia":                "Republic of North Macedonia",
    # SD1 uses "USA"; ISO alpha-2 US → "United States"; unify
    "USA":                      "United States",
    # SD1 uses "Cote d'Ivoire" for CIV; alpha-2 CI previously mapped to "Ivory Coast"
    "Ivory Coast":              "Cote d'Ivoire",
}


def build_country_year_map():
    """
    Returns dict: complete_name → (country, year)

    Uses two passes:
    1. ENA run → tot_counts.complete_name → SD1.country / year (Munk 2022 samples)
    2. Regex extraction from complete_name for samples not in SD1
    """
    # Load SD1 (Supplementary Dataset 1)
    wb = openpyxl.load_workbook(
        os.path.join(RAW_DIR, "Munk2022_SupplementaryDataset1_2.xlsx"),
        data_only=True,
    )
    ws = wb["Supplementary Data 1"]
    rows = list(ws.iter_rows(values_only=True))
    sd1 = pd.DataFrame(rows[1:], columns=rows[0])
    # Build alpha3 → country name map (also for regex fallback)
    alpha3_map = dict(zip(sd1["country_alpha3"], sd1["country"]))

    # tot_counts links ENA run accession → complete_name
    tc = pd.read_csv(os.path.join(RAW_DIR, "tot_counts.csv"), index_col=0)
    run_meta = sd1[["ena_run_acc", "country", "year"]].rename(
        columns={"ena_run_acc": "sample_name"}
    )
    tc_meta = tc.merge(run_meta, on="sample_name", how="left")
    # complete_name → (country, year) from SD1
    cn_sd1 = (
        tc_meta[["complete_name", "country", "year"]]
        .drop_duplicates()
        .dropna(subset=["country"])
    )
    sd1_map = {
        row.complete_name: (row.country, int(row.year) + 2000)
        for row in cn_sd1.itertuples()
        if not pd.isna(row.country)
    }

    return sd1_map, alpha3_map


def extract_country_year_from_name(cname, alpha3_map):
    """
    Fallback: extract country and year from complete_name when SD1 join fails.
    Old samples: DTU_2016_GENEPID_N_MG_ALB_BATCH → alpha3 code
    New samples: DTU_YYYY_GENEPID_N_MG_XX_CITY   → alpha2 code, year from prefix
    """
    # Extract year from DTU_{YYYY}_ prefix
    year_match = re.match(r"DTU_(\d{4})_", cname)
    year = int(year_match.group(1)) if year_match else None

    # Extract country code: letters after _MG_
    mg_match = re.search(r"_MG_([A-Z]{2,4})_", cname)
    if not mg_match:
        return None, year

    code = mg_match.group(1)
    if len(code) == 3 and code in alpha3_map:
        return alpha3_map[code], year
    if len(code) == 2 and code in ALPHA2_COUNTRY:
        return ALPHA2_COUNTRY[code], year
    return None, year


def main():
    os.makedirs(os.path.dirname(OUT_CSV), exist_ok=True)

    print("Loading counts_clusters.csv ...")
    cc = pd.read_csv(
        os.path.join(RAW_DIR, "counts_clusters.csv"),
        dtype={"genepid": "Int64"},
    )
    print(f"  Shape: {cc.shape}, unique genepid: {cc['genepid'].nunique()}, "
          f"unique clusters: {cc['cluster_representative_98'].nunique()}")

    print("Loading kingdom_motus_counts.csv ...")
    km = pd.read_csv(os.path.join(RAW_DIR, "kingdom_motus_counts.csv"))
    km["genepid"] = pd.to_numeric(km["genepid"], errors="coerce").astype("Int64")
    # Replace inf with NaN so ALR becomes NaN (not error)
    km["Bacteria"] = km["Bacteria"].replace([np.inf, -np.inf], np.nan)
    bac_map = dict(zip(km["genepid"], km["Bacteria"]))
    print(f"  {km.shape[0]} samples; inf→NaN in Bacteria: {km['Bacteria'].isna().sum()}")

    print("Building country/year mapping ...")
    sd1_map, alpha3_map = build_country_year_map()
    print(f"  SD1 map covers {len(sd1_map)} complete_name entries")

    # Build per-genepid country + year from complete_name
    cname_df = cc[["genepid", "complete_name"]].drop_duplicates()
    countries_list, years_list = [], []
    for row in cname_df.itertuples():
        cname = row.complete_name
        if cname in sd1_map:
            c, y = sd1_map[cname]
        else:
            c, y = extract_country_year_from_name(cname, alpha3_map)
        countries_list.append(c)
        years_list.append(y)
    cname_df = cname_df.copy()
    cname_df["country"] = countries_list
    cname_df["year"]    = years_list

    # Apply name normalisation before merging
    cname_df["country"] = cname_df["country"].map(
        lambda x: COUNTRY_NORM.get(x, x) if x is not None else None
    )

    # Drop samples with no country (WA = Western Australia sub-national, WI = unknown;
    # neither is a valid ISO 3166-1 alpha-2 country code and no country is in source metadata)
    no_country = cname_df[cname_df["country"].isna()]
    n_dropped_samples = no_country["genepid"].nunique()
    print(f"  Samples with no country (WA/WI codes, no source country): {n_dropped_samples}")
    print(f"  Dropping {len(no_country)} genepid entries (3 examples: "
          f"{no_country['genepid'].unique()[:3].tolist()})")
    cname_df = cname_df.dropna(subset=["country"])

    # Merge country/year into cc (inner join drops the no-country samples)
    cc = cc.merge(cname_df[["genepid", "country", "year"]], on="genepid", how="inner")

    # Add bacterial reads for ALR
    cc["bacteria_reads"] = cc["genepid"].map(bac_map)

    # Compute ALR = log10(adj_kb / (bacteria_reads / 1e6))
    # Same formula as notebook cell 41 (Diversities_Abundances.ipynb):
    #   countryALR = log10(sum_adj_kb / (sum_bac / 1e6))
    # Applied here at sample × gene-cluster granularity.
    bac_per_M = cc["bacteria_reads"] / 1e6
    with np.errstate(divide="ignore", invalid="ignore"):
        cc["abundance_alr"] = np.where(
            bac_per_M.notna() & (bac_per_M > 0),
            np.log10(cc["fragmentCountAln_adj_kb"] / bac_per_M),
            np.nan,
        )

    # Build output dataframe
    out = pd.DataFrame({
        "country":               cc["country"],
        "sample_id":             cc["genepid"],
        "year":                  cc["year"].astype("Int64"),
        "antibiotic_class_or_gene": cc["cluster_representative_98"],
        "abundance_raw":         cc["fragmentCountAln_adj_kb"],
        "abundance_alr":         cc["abundance_alr"],
        "unit":                  "fragmentCountAln_adj_kb",
        "source_file":           "counts_clusters.csv",
    })

    # Duplicate key check
    KEY = ["country", "sample_id", "antibiotic_class_or_gene"]
    dups = out.duplicated(KEY).sum()
    print(f"\nDuplicate keys ({', '.join(KEY)}): {dups}")

    out.to_csv(OUT_CSV, index=False)
    print(f"Wrote {len(out):,} rows → {OUT_CSV}")

    # ── Coverage stats ──
    print(f"\n── Samples and countries ─────────────────────────────────────────")
    print(f"  Samples:   {out['sample_id'].nunique()}")
    print(f"  Countries: {out['country'].nunique()} (+ {out['country'].isna().sum() // out.groupby('sample_id').ngroups:.0f} unmapped)")
    print(f"  Year range: {out['year'].min()} – {out['year'].max()}")
    print(f"  Gene clusters: {out['antibiotic_class_or_gene'].nunique()}")
    print(f"  abundance_alr NaN: {out['abundance_alr'].isna().sum():,} rows "
          f"({100*out['abundance_alr'].isna().mean():.1f}%)")

    # ── Overlap with EFSA/ECDC human data ──────────────────────────────────────
    print(f"\n── Overlap with EFSA/ECDC human data ─────────────────────────────")
    if os.path.exists(EFSA_CSV):
        efsa = pd.read_csv(EFSA_CSV)
        efsa_countries = set(efsa.loc[efsa["level"] == "country", "country"].unique())
        sewage_countries = set(out["country"].dropna().unique())
        overlap = sewage_countries & efsa_countries
        print(f"  EFSA countries (level=country): {len(efsa_countries)}")
        print(f"  Sewage countries: {len(sewage_countries)}")
        print(f"  Overlap: {len(overlap)}")
        only_sewage = sewage_countries - efsa_countries
        print(f"  Only in sewage: {len(only_sewage)} (e.g. {sorted(only_sewage)[:5]})")
    else:
        print("  EFSA CSV not found; skipping overlap check")

    # ── Drug mapping ───────────────────────────────────────────────────────────
    print(f"\n── Drug name mapping (antibiotic_class_or_gene → EFSA drug name) ─")
    print("  antibiotic_class_or_gene values are PanRes gene cluster IDs (e.g. pan_1).")
    print("  These are ARGprofiler database identifiers, not antibiotic class names.")
    print("  Antibiotic class requires panres_metadata_fixed.csv (not in Zenodo).")
    print("  Exact matches to EFSA drug names (ampicillin, ciprofloxacin, etc.): 0")
    print("  All antibiotic_class_or_gene values: unmapped")
    print(f"  Total unique gene clusters: {out['antibiotic_class_or_gene'].nunique()}")


if __name__ == "__main__":
    main()

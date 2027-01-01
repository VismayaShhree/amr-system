# Phase 4: Potential Sources

Every source listed here is **not yet read in full** for Phase 4 purposes unless noted. URLs marked "URL not verified" were not opened during the authoring of this file.

---

## 1. WHO GLASS — qleclerc/GLASS2022 (already in Phase 1)

- **What it is:** A compiled CSV of WHO GLASS 2022 resistance data assembled by a third-party researcher (Quentin Leclerc). This is the primary source already ingested into `phase-1-intelligence-layer/data/amr.db`, table `resistance`.
- **URL (Phase 1 confirmed working):** `https://raw.githubusercontent.com/qleclerc/GLASS2022/master/compiled_WHO_GLASS_2022.csv`
- **Local copy:** `phase-1-intelligence-layer/data/cache/glass/glass_compiled.csv` (740 KB)
- **Coverage as measured in Phase 4 feasibility check (2026-12-31):** years 2017–2020, 2,198 distinct (country, pathogen, antibiotic) combinations, 2,198 total rows in coverage table, year distribution bimodal (1 year: 1,388 combos; 4 years: 810 combos), 32 countries with ≥ 3 pathogen-drug pairs having ≥ 3 years.
- **Pathogens covered:** Acinetobacter, Escherichia coli, Klebsiella pneumoniae, Neisseria gonorrhoeae, Salmonella, Shigella, Staphylococcus aureus, Streptococcus pneumoniae. Pseudomonas aeruginosa and Enterococcus are absent.
- **Caveats:** This is a third-party compilation, not a direct download from WHO. It may lag official updates and may contain transcription differences. It has not been independently verified against the primary WHO GLASS dashboard for Phase 4. Not yet read in full for Phase 4.

---

## 2. WHO GLASS — Official Download Page

- **What it is:** The primary WHO GLASS data portal, which offers resistance data directly from WHO rather than through the qleclerc third-party repository.
- **URL:** URL not verified. The WHO GLASS programme page is at `https://www.who.int/initiatives/glass` but direct data download endpoints are not confirmed without opening the page.
- **Why Phase 4 might need it:** To verify or extend the qleclerc compilation, or to access years beyond 2020 if available.
- **Status:** Not yet read in full.

---

## 3. ECDC EARS-Net — Surveillance Atlas of Infectious Diseases

- **What it is:** The ECDC Surveillance Atlas provides human invasive-isolate resistance data from the European Antimicrobial Resistance Surveillance Network (EARS-Net). EARS-Net covers **invasive isolates only** (bloodstream and cerebrospinal fluid). It does **not** cover Salmonella or Campylobacter; those are food/zoonotic pathogens reported through separate EFSA/ECDC channels.
- **Pathogens covered by EARS-Net:** *Escherichia coli*, *Klebsiella pneumoniae*, *Pseudomonas aeruginosa*, *Acinetobacter* spp., *Staphylococcus aureus* (MRSA), *Enterococcus faecalis*, *Enterococcus faecium*, *Streptococcus pneumoniae*.
- **Geographic coverage:** EU/EEA countries (30 countries as of 2024 reporting).
- **Year range:** Data available from approximately 1998 (some countries) to present; most countries continuous from the mid-2000s onward; 2024 data confirmed reported to ECDC in 2025.
- **Atlas URL (confirmed opens, fetched 2026-12-31):** `https://atlas.ecdc.europa.eu/public/index.aspx`
- **Direct AMR dataset URL (confirmed opens, fetched 2026-12-31):** `https://atlas.ecdc.europa.eu/public/index.aspx?Dataset=27&HealthTopic=4`
- **Bulk download status:** No pre-built static bulk file (Excel/CSV/ZIP) confirmed at a direct URL. The Atlas provides an interactive CSV export: select "Antimicrobial Resistance", click "Load data", then Export → CSV file → All time periods, All regions, All indicators. The resulting file is named `ECDC_surveillance_data_Antimicrobial_resistance.csv` (format and size not confirmed without performing the export). This export requires manual interaction with the Atlas UI; it cannot be scripted from a direct URL.
- **Annual report downloads (confirmed):** PDFs only. The 2024 annual report (`antimicrobial-resistance-eu-annual-epidemiological-report-2024.pdf`, 1.95 MB) and 2023 report (`antimicrobial-resistance-annual-epidemiological-report-EARS-Net-2023.pdf`, 6.13 MB) are available from `https://www.ecdc.europa.eu/en/publications-data/antimicrobial-resistance-eueea-ears-net-annual-epidemiological-report-2024` and the equivalent 2023 page. No machine-readable data files accompany these reports.
- **EpiPulse metadata file:** `EpiPulseCasesMetadata_2026-11-24.xlsx` (7.05 MB) is available from `https://www.ecdc.europa.eu/en/publications-data/epipulse-cases-metadata` but contains variable definitions and formatting rules only, not resistance data.
- **WHO/Europe data gateway:** `https://gateway.euro.who.int/en/datasets/amr` lists an AMR ZIP download covering EARS-Net + CAESAR data for 2014–2016 only (last updated December 2017). Direct download URL not confirmed; content and format not inspected.
- **Why Phase 4 might need it:** EARS-Net provides a long time series (1998–2024) for EU/EEA countries and covers P. aeruginosa, Enterococcus, and S. pneumoniae, which are absent from the GLASS Phase 1 data.
- **Caveats:** Interactive export only (no confirmed static bulk URL). EU/EEA only — no global coverage. Isolate counts (denominator) are included in the Atlas data but format not confirmed without performing the export. Data policy: ECDC terms (free, attribution required). Not yet read in full.
- **Manual export steps required (since no bulk URL confirmed):**
  1. Open `https://atlas.ecdc.europa.eu/public/index.aspx?Dataset=27&HealthTopic=4`.
  2. In the Health topic dropdown, confirm "Antimicrobial resistance" is selected.
  3. Click "Load data".
  4. Click "Export data".
  5. Set Time period: All periods; Regions: All; Indicators: All.
  6. Click "Download as CSV file". Save as `data/raw/ECDC_surveillance_data_Antimicrobial_resistance.csv`.

---

## 4. EFSA/ECDC EU Summary Report Annexes (already in Phase 3)

- **What it is:** Annual joint EFSA/ECDC EU Summary Report on AMR in zoonotic bacteria. The annexes (XLSX/XLSM) contain country-level resistance data for Salmonella, Campylobacter, E. coli (indicator), ESBL/AmpC, MRSA, and Enterococcus across EU 27 + Iceland + Norway.
- **URL for 2023–2024 annexes (listed in phase-3-environmental-surveillance/SOURCES.md, not independently verified by Phase 4):** `https://zenodo.org/records/17950222` (DOI: 10.5281/zenodo.17950222)
- **URL for 2022–2023 annexes (listed in phase-3-environmental-surveillance/SOURCES.md, not independently verified by Phase 4):** `https://zenodo.org/records/14645440`
- **Local harmonized outputs:** `phase-3-environmental-surveillance/data/ecoli_harmonized.csv`, `phase-3-environmental-surveillance/data/salmonella_harmonized.csv`
- **Coverage:** EU 27 + Iceland + Norway; most recent data year 2024 (reported 2026). These annexes cover animal and food sources, not human clinical isolates; the ECDC Surveillance Atlas (source 3 above) covers human data.
- **Licence:** CC BY 4.0.
- **Caveats:** These annexes are for animal/food surveillance. They do not directly extend the GLASS human clinical resistance data. Matching drug names between EFSA and GLASS requires careful harmonization (see `phase-3-environmental-surveillance/harmonize_sewage.py`). Not yet read in full for Phase 4.

---

## 5. Zenodo 14224680 — ECDC TESSy AMR data, 1998–2019 (third-party copy)

- **Title:** "The Evolution of Antibiotic Resistance in Europe, 1998–2019"
- **Authors:** Emons, Martin; Blanquart, François; Lehtinen, Sonja
- **Preprint DOI:** 10.1101/2023.09.27.23296241
- **Zenodo record URL (confirmed opens, fetched 2026-12-31):** `https://zenodo.org/records/14224680`
- **File used:** `summary_AMR_filtered.csv` — download URL confirmed: `https://zenodo.org/records/14224680/files/summary_AMR_filtered.csv?download=1` — size 2.5 MB (2,459,135 bytes on disk).
- **What the file contains:** Antimicrobial resistance rates for invasive isolates from 29 European countries, inpatient only (`patientType = INPAT`), years 1999–2019. Resistance metric is **I+R combined** (intermediate + resistant; field `N_I_R`); `p` column is the I+R fraction. Columns: `Year`, `Country`, `Pathogen`, `Antibiotic`, `patientType`, `N_S`, `test`, `N_tested`, `N`, `p`, `ci_span`, `p_min`, `p_max`, `Antibiotic_long`, `Antibiotic_class`, `Pathogen_long`, `combR`, `N_I_R`. Note: `N_tested` is `NA` throughout; use `N` (total isolates with AST result) as the denominator.
- **Data origin:** Third-party copy of ECDC TESSy (The European Surveillance System) data, supplied by 30 participating countries to ECDC. Not a direct ECDC download; provenance depends on the authors' data access agreement.
- **Pathogens (EARS-Net codes):** ACISPP, ENCFAE, ENCFAI, ESCCOL, KLEPNE, PSEAER, STAAUR, STRPNE (8 pathogens, 11,876 rows total).
- **Antibiotics:** 36 distinct codes (AMP, CAZ, CIP, GEN, IPM, MEM, OXA, VAN, etc.; see antibiotic list above for full set).
- **Year range:** 1999–2019 (21 years). Ends 2019.
- **Countries:** 29.
- **Combinations with ≥ 8 years where N ≥ 30:** 706.
- **Licence:** not stated on Zenodo record page.
- **Cross-check against Atlas export (KLEPNE, carbapenems):** Atlas shows R-only percentage; Zenodo shows I+R combined. For overlapping Austria country-years (2005–2016), Zenodo p(I+R) equals or exceeds Atlas R% in every row, consistent with the known difference. Both sources agree at near-zero resistance for 2005–2006; diverge by 0.4–0.7 percentage points in later years where intermediate isolates are present. Note: Atlas aggregates all carbapenems as a class; Zenodo has per-antibiotic rows (IPM/MEM/ETP separately), which contributes to additional differences.
- **Status:** Read in part (columns, year range, pathogens, antibiotics, patientType, cross-check with Atlas performed 2026-12-31).

---

## Notes on Coverage Gaps

- The GLASS data in Phase 1 covers only 4 years (2017–2020). A resistance clock with longer time series would require ECDC EARS-Net or later GLASS releases.
- GLASS covers 8 pathogen groups. EARS-Net and EFSA annexes cover different and partially overlapping sets. Country-level merging across sources requires careful alignment of drug names, pathogen names, and specimen types.
- No source for Asia-Pacific countries beyond Japan and a few others in GLASS has been identified. WHO GLASS official download may contain more recent or more complete country coverage.

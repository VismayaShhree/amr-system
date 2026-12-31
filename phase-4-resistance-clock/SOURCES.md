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

- **What it is:** The European Centre for Disease Prevention and Control (ECDC) Surveillance Atlas, which provides human clinical isolate resistance data for EU/EEA countries through EARS-Net (European Antimicrobial Resistance Surveillance Network). Tabular export is available within the interactive tool.
- **URL (listed in phase-3-environmental-surveillance/SOURCES.md, not independently verified by Phase 4):** `https://atlas.ecdc.europa.eu/public/index.aspx`
- **Coverage:** Salmonella, Campylobacter, and other pathogens; EU/EEA countries; years 2000–present (ongoing).
- **Why Phase 4 might need it:** EARS-Net covers EU countries with multi-year time series that could substantially extend the 2017–2020 window available in GLASS for EU member states.
- **Caveats:** Interactive tool; tabular download is not a single bulk file. Data policy is ECDC terms (free, attribution). Not yet read in full.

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

## Notes on Coverage Gaps

- The GLASS data in Phase 1 covers only 4 years (2017–2020). A resistance clock with longer time series would require ECDC EARS-Net or later GLASS releases.
- GLASS covers 8 pathogen groups. EARS-Net and EFSA annexes cover different and partially overlapping sets. Country-level merging across sources requires careful alignment of drug names, pathogen names, and specimen types.
- No source for Asia-Pacific countries beyond Japan and a few others in GLASS has been identified. WHO GLASS official download may contain more recent or more complete country coverage.

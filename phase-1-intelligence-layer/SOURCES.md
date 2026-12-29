# Phase 1 Data Sources

## DRAMP (general antimicrobial peptides)

- **URL**: `https://ndownloader.figshare.com/files/49808610` (Figshare mirror of DRAMP 4.0 general_amps.xlsx)
- **Retrieved**: 2026-12-29
- **File**: `data/cache/dramp/dramp_general.xlsx` (2.4 MB)
- **Row count**: 11,612 raw rows → 11,612 molecules (1:1, no filtering)

## APD (Antimicrobial Peptide Database)

- **URL**: `https://aps.unmc.edu/assets/sequences/APD_sequence_release_09142020.fasta`
- **Retrieved**: 2026-12-29
- **File**: `data/cache/apd/apd_sequences.fasta` (362 KB)
- **Row count**: 3,167 FASTA records → 3,167 molecules (1:1, no filtering)
- **Caveat**: This FASTA release dates from September 2020. It does not include peptides added to APD after that date. The file contains sequences and names only — no activity or MIC data.

## ChEMBL (small molecules with MIC data)

- **API**: `chembl_webresource_client` Python library. Queried `activity.filter(target_chembl_id=..., standard_type="MIC", standard_relation="=")` for 8 GLASS priority pathogens.
- **Retrieved**: 2026-12-29
- **File**: `data/cache/chembl/chembl_mic.json` (2.1 MB)
- **Row count**: 5,934 raw activity records → 2,784 unique molecules (multiple MIC measurements per molecule collapsed)
- **Caveat**: This is a capped sample, not an exhaustive extract. The ingestor queries at most 3 organism-level targets per pathogen and caps at 500 activity records per target. The full ChEMBL database contains far more MIC data for these organisms.

## GLASS (WHO resistance surveillance)

- **URL**: `https://raw.githubusercontent.com/qleclerc/GLASS2022/master/compiled_WHO_GLASS_2022.csv`
- **Retrieved**: 2026-12-29
- **File**: `data/cache/glass/glass_compiled.csv` (740 KB)
- **Row count**: 6,403 CSV lines (1 header + 6,402 data rows) → 6,402 resistance records
- **Caveat**: This CSV comes from the third-party repository `qleclerc/GLASS2022`, not directly from the WHO GLASS dashboard. It is a compiled snapshot of WHO GLASS 2022 data. It may lag behind the official WHO dataset and has not been independently verified against the primary source.

## DBAASP

- **Status**: Not ingested. The DBAASP REST API (`https://dbaasp.org/api/v2/peptides`) returns HTTP 403 from non-browser clients as of 2026-12-29.

## Matching caveat

The matching step (8 pathogens matched to candidates) is a first-pass demo. It uses substring matching on organism names in the `target_organisms` JSON column, with genus-level fallback and synonym normalization. It is not a validated scientific finding and should not be treated as one.

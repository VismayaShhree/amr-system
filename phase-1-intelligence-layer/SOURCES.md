# Phase 1 Data Sources

All files retrieved 2026-12-29. Cached under `data/cache/`; excluded from git by `.gitignore`.

## DRAMP (general antimicrobial peptides)

- **URL**: `https://ndownloader.figshare.com/files/49808610`
- **Mirror**: Figshare DOI 10.6084/m9.figshare.27233508 (`general_amps.xlsx` from DRAMP 4.0)
- **File**: `data/cache/dramp/dramp_general.xlsx` (2.4 MB)
- **Row count**: 11,612 raw rows → 11,612 molecules (1:1, no filtering)
- **Caveats**: DRAMP's direct download endpoint (`dramp.cpu-bioinfor.org`) returns HTTP 403 from non-browser clients. The Figshare mirror is used instead. Activity and MIC values are embedded as free text in the `Target_Organism` column; they are stored as-is and are not normalized or validated.

## APD (Antimicrobial Peptide Database)

- **URL**: `https://aps.unmc.edu/assets/sequences/APD_sequence_release_09142020.fasta`
- **File**: `data/cache/apd/apd_sequences.fasta` (362 KB)
- **Row count**: 3,167 FASTA records → 3,167 molecules (1:1, no filtering)
- **Caveats**: This FASTA release dates from September 2020. Peptides added to APD after that date are absent. The file contains sequences and names only — no MIC or activity values. APD peptide order in the report is by organism match quality, not potency.

## ChEMBL (small molecules with MIC data)

- **API**: `chembl_webresource_client` Python library. For each of 8 GLASS priority pathogens, queries `target.filter(organism__icontains=genus, target_type="ORGANISM")`, then `activity.filter(target_chembl_id=..., standard_type="MIC", standard_relation="=")`, capped at 3 targets per pathogen and 500 records per target.
- **File**: `data/cache/chembl/chembl_mic.json` (2.1 MB)
- **Raw records**: 5,934 activity records fetched. After filtering (non-ug/mL units removed: 243; MIC ≤ 0 removed: 7): 5,684 kept, collapsed to 2,582 unique molecules.
- **Molecule metadata**: `max_phase` and `pref_name` fetched separately in batches of 50. Some batches returned HTTP 500/504 errors; those molecules fall back to their ChEMBL ID as name and NULL max_phase.
- **Strain type classification**: each assay description is classified as `resistant`, `susceptible`, or `unknown` using 31 regex patterns with word boundaries. Counts across all stored MIC records: resistant 726, susceptible 1,187, unknown 3,642 (66%). Salmonella has 0 resistant-strain records; E. coli has 9; P. aeruginosa has 14.
- **Caveats**: this is a capped sample. Several API calls returned HTTP 504 errors (Pseudomonas aeruginosa CHEMBL348, Salmonella CHEMBL612293) and those targets were skipped. The full ChEMBL database contains substantially more MIC data for these organisms. A "resistant" label does not identify which drug the strain resists.

## GLASS (WHO resistance surveillance)

- **URL**: `https://raw.githubusercontent.com/qleclerc/GLASS2022/master/compiled_WHO_GLASS_2022.csv`
- **File**: `data/cache/glass/glass_compiled.csv` (740 KB)
- **Row count**: 6,403 CSV lines (1 header + 6,402 data rows) → 6,402 resistance records
- **Coverage**: years 2017–2020, 8 pathogen groups (Acinetobacter, Escherichia coli, Klebsiella pneumoniae, Neisseria gonorrhoeae, Salmonella, Shigella, Staphylococcus aureus, Streptococcus pneumoniae). Pseudomonas aeruginosa and Enterococcus are absent.
- **Caveats**: this CSV is from the third-party repository `qleclerc/GLASS2022`, not directly from the WHO GLASS dashboard. It has not been independently verified against the primary WHO source. It may lag behind official updates and may contain transcription differences. The isolate counts used for resistance weighting are `InterpretableAST` (denominator) and `Resistant` (numerator), which are the columns present in this CSV.

## DBAASP

- **Status**: Endpoint verified, full ingest not run yet. See `DBAASP_CHECK.md` for field names, the activity-field trap, and terms notes.
- **Base URL**: `https://dbaasp.org`
- **Detail endpoint**: `GET /peptides/{id}` — verified HTTP 200 for IDs 1 and 107.
- **List endpoint**: `GET /peptides?limit=100&offset=N` — returns `{"data": [...], "totalCount": 25542}`. Pagination terminates when `offset >= totalCount`. Count verified against `totalCount` before writing cache.
- **Total peptides**: 25,542 as of 2027-01-02.
- **Estimated ingest time**: ~7 hours 10 minutes at 1 request/second. Resumable: re-run after interruption; already-saved detail files are skipped.
- **Previous blocker resolved**: The earlier 403 was caused by the wrong base URL (`https://dbaasp.org/api/v2`). The correct base is `https://dbaasp.org`.
- **Activity field caveat**: DBAASP's `activity` field is a server-computed µg/mL conversion. It is wrong for peptides with empty top-level sequences (uses MW of water 18.02 g/mol instead of the peptide MW). Downstream code must use `concentration` + `unit` and compute its own conversion.
- **Terms**: redistribution with attribution permitted; bulk access and rate limits not addressed.
- **Disclaimer**: DBAASP does not guarantee the accuracy of the data or its suitability for any particular purpose.
- **Acknowledgement** (required in any public material using DBAASP data): "Data were obtained from the DBAASP (https://dbaasp.org) which is an open-access AMP data resource supported by I. Beritashvili Center of Experimental Biomedicine (IBCEB), Tbilisi, Georgia and the National Institute of Allergy and Infectious Diseases (NIAID) Office of Cyber Infrastructure and Computational Biology (OCICB) in Bethesda, MD. These data were collected and submitted by members of the DBAASP team."
- **Citation** (required in any public material using DBAASP data): Pirtskhalava M, Amstrong AA, Grigolava M, Chubinidze M, Alimbarashvili E, Vishnepolsky B, Gabrielian A, Rosenthal A, Hurt DE, Tartakovsky M. DBAASP v3: database of antimicrobial/cytotoxic activity and structure of peptides as a resource for development of new therapeutics. Nucleic Acids Research 49(D1):D288-D297, 8 January 2021. https://doi.org/10.1093/nar/gkaa991

**Do not run the full fetch from the Claude terminal.** Run it from a normal terminal tab.

To run the full ingest (from the repository root):

```bash
python -m phase-1-intelligence-layer ingest
```

To keep the Mac awake for the full ~7 hours:

```bash
caffeinate -i python -m phase-1-intelligence-layer ingest
```

To resume an interrupted fetch, run the same command again. The ingestor writes one JSON file per peptide to `data/cache/dbaasp/details/{id}.json` and records all IDs in `data/cache/dbaasp/ids.json`. Already-saved detail files are skipped automatically.

## Drug class exclusion

RDKit SMARTS substructure patterns are used to exclude small molecules belonging to the same drug class as the antibiotic(s) the pathogen is already resistant to. Patterns cover: quinolone/fluoroquinolone core, beta-lactam ring (with ring-analysis to distinguish penicillins, cephalosporins, and carbapenems), and sulfonamide group. A name-substring fallback covers molecules without a parseable SMILES. Unusual structural analogs that share drug-class activity without the canonical scaffold will not be excluded.

## General caveats

The matching step surfaces molecules with published in-vitro activity against a given organism class. It is not evidence that any molecule works against a clinical isolate, is safe, or is suitable for development. The output is a shortlist for expert review only.

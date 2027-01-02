# Phase 1: Intelligence Layer

## What it does

Fetches antimicrobial peptide and small molecule data from four public databases, stores them in a local SQLite database alongside WHO GLASS resistance surveillance records, and matches each high-resistance pathogen against candidate molecules that have known in-vitro activity against that organism. For each pathogen it identifies which drug classes are already failing (by resistance rate and isolate count), excludes those classes from candidates using RDKit substructure matching, and renders a Markdown report with separate peptide and small molecule tables, MIC values, strain type, and approved-drug status.

## Inputs

| Source | Type | Retrieved | Records |
|--------|------|-----------|---------|
| [DRAMP 4.0](https://dramp.cpu-bioinfor.org/) via [Figshare](https://ndownloader.figshare.com/files/49808610) | Antimicrobial peptides | 2026-12-29 | 11,612 |
| [APD](https://aps.unmc.edu/AP/) FASTA (Sep 2020 release) | Antimicrobial peptides | 2026-12-29 | 3,167 |
| [ChEMBL](https://www.ebi.ac.uk/chembl/) REST API | Small molecules with MIC data | 2026-12-29 | 2,582 |
| [qleclerc/GLASS2022](https://github.com/qleclerc/GLASS2022) compiled CSV | Resistance surveillance | 2026-12-29 | 6,402 records |

See [SOURCES.md](SOURCES.md) for exact URLs, file sizes, and row-level caveats.

## How to run

Run every command from the repository root.

```bash
pip install -r requirements.txt
cp .env.example .env   # ANTHROPIC_API_KEY required only for --no-llm=false

# Fetch all data sources and populate the database
python -m phase-1-intelligence-layer ingest

# Generate a structured report (no Claude call required)
python -m phase-1-intelligence-layer report --min-pct 25 --no-llm

# Full pipeline in one command
python -m phase-1-intelligence-layer run --min-pct 25
```

The `--min-pct` flag sets the minimum weighted resistance percentage to include a pathogen. `--no-llm` skips the Claude narrative and writes a data-only Markdown table.

## Output

The report (`data/reports/alert_*.md`) contains one section per pathogen, with:

- **Resistance profile table**: antibiotic, drug class, isolate-weighted resistance %, total isolate count, country count, and year range.
- **Excluded drug classes**: classes dropped from candidates because the pathogen is already resistant to them, detected by RDKit SMARTS substructure.
- **Peptide candidates table**: name, source database, exact-species or genus-level match, partial sequence.
- **Small molecule candidates table**: name, match level, best MIC (ug/mL), strain type the MIC was measured on (resistant/susceptible/unknown), truncated SMILES, approved-drug flag (ChEMBL max_phase ≥ 4).

## Limitations

- **GLASS data coverage**: the resistance records come from a third-party compiled copy (`qleclerc/GLASS2022`) of WHO GLASS data, covering years 2017–2020 only. The dataset includes 8 pathogen groups: Acinetobacter, Escherichia coli, Klebsiella pneumoniae, Neisseria gonorrhoeae, Salmonella, Shigella, Staphylococcus aureus, and Streptococcus pneumoniae. It does not include Pseudomonas aeruginosa, Enterococcus, or any pathogen added to GLASS after 2022.

- **ChEMBL is a capped sample**: the ingestor queries at most 3 organism-level ChEMBL targets per pathogen and caps at 500 activity records per target. Several queries returned HTTP 504 errors and were skipped. The 2,582 molecules in the database are not an exhaustive extract of ChEMBL MIC data.

- **MIC strain type is mostly unknown**: across all 5,555 ChEMBL MIC records stored, 3,642 (66%) are classified as `unknown` because the assay description does not mention resistant or susceptible strain markers. 726 (13%) are `resistant`; 1,187 (21%) are `susceptible`. Where strain type is unknown, the MIC may come from a standard laboratory susceptible strain, which overstates potency against a clinical resistant isolate.

- **"Resistant" label does not name the drug**: a record classified as `resistant` means the assay description mentioned resistance, but not necessarily resistance to the drug being tested. The molecule may still be active against that strain — the label only signals that the strain was resistant to something.

- **Sparse resistant-strain data for key pathogens**: Salmonella has 0 resistant-strain MIC records; Escherichia coli has 9; Pseudomonas aeruginosa has 14. For these pathogens the ranked candidate list is based almost entirely on susceptible-strain or unknown-strain assays.

- **Peptides have no MIC values**: DRAMP and APD peptides are matched by organism name in the `Target_Organism` field, not by activity value. They appear in the report ordered by match quality (exact species before genus), but there is no MIC-based ranking. Some entries list organism names without quantitative data.

- **Drug class exclusion can miss analogs**: exclusion uses RDKit SMARTS substructure patterns for quinolone core, beta-lactam ring (with penicillin / cephalosporin / carbapenem subclassification), and sulfonamide group. Unusual structural analogs or prodrugs that share drug-class activity without the canonical scaffold will not be excluded.

- **DBAASP not yet fully ingested**: endpoints and field names are fully verified (25,542 peptides, list returns `{"data": [...], "totalCount": N}`). Full ingest has not been run — it takes approximately 7 hours at 1 request/second and is resumable. Run it from a normal terminal tab, not from the Claude terminal, using `caffeinate -i python -m phase-1-intelligence-layer ingest` (see `SOURCES.md` and `DBAASP_CHECK.md` for the exact command and full details including the activity-field trap). Any public material that includes DBAASP-derived data must carry the acknowledgement and citation in `SOURCES.md`.

- **This output is a shortlist for expert review**: the report surfaces molecules with published in-vitro activity against a given organism class. It is not evidence that any molecule works against a clinical isolate, is safe, or is suitable for development. All entries require independent experimental validation.

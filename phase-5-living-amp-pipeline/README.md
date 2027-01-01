# Phase 5: Living AMP Pipeline

## Purpose

Score every published antimicrobial peptide (AMP) against the current resistance
picture, keep the list current as databases and surveillance data update, and
report what changed between runs (new peptides added, MIC data newly available,
coverage gaps opened or closed against priority pathogens).

## Status

Planning

---

## Feasibility

Numbers are from the Phase 1 cache (fetched 2026-12-29) and the Phase 1 `amr.db`
molecules table (`mol_type = 'peptide'`).

### (a) Peptides per source

| Source | Peptide rows |
|--------|-------------|
| DRAMP  | 11,612      |
| APD    | 3,167       |
| **Total** | **14,779** |

The DRAMP cache is DRAMP 4.0 (`general_amps.xlsx` from
Figshare DOI 10.6084/m9.figshare.27233508.v2, published 2024-10-15).
The APD cache is the September 2020 FASTA release (`APD_sequence_release_09142020.fasta`).

### (b) Sequences present

All 14,779 peptide rows in the DB have a non-empty sequence field.
In the raw DRAMP xlsx, 11,610 / 11,612 rows have a sequence (2 missing).
All 3,167 APD FASTA records have a sequence.

### (c) Overlap between sources

Exact match after uppercasing:

| Metric | Count |
|--------|-------|
| Sequences in DRAMP only | 9,178 |
| Sequences in APD only | 1,222 |
| Sequences in **both** (exact) | 2,222 |
| **Unique sequences total** | **11,400** |

### (d) DRAMP fields and numeric MIC

Raw DRAMP xlsx columns (27 total):

`DRAMP_ID`, `Sequence`, `Sequence_Length`, `Name`, `Swiss_Prot_Entry`, `Family`,
`Gene`, `Source`, `Activity`, `Protein_existence`, `Structure`,
`Structure_Description`, `PDB_ID`, `Comments`, `Target_Organism`,
`Hemolytic_activity`, `Linear/Cyclic/Branched`, `N-terminal_Modification`,
`C-terminal_Modification`, `Other_Modifications`, `Stereochemistry`,
`Cytotoxicity`, `Binding_Traget`, `Pubmed_ID`, `Reference`, `Author`, `Title`

No dedicated numeric MIC column exists. MIC values are embedded as free text
inside `Target_Organism` (e.g., `Staphylococcus aureus (MIC=4 μg/ml)`).
The `Activity` field is categorical only (e.g., "Antimicrobial, Antibacterial, Anti-Gram+").

Parseable numeric MIC (regex `MIC[=:≤≥<>]<number><unit>`) in DRAMP:

| Field searched | Rows with MIC | Dominant units |
|----------------|--------------|----------------|
| Target_Organism | 2,265 | µg/ml, µM, mg/L, nM |
| Comments | 12 | µg/ml |
| Either (deduplicated) | 2,269 | — |

APD provides FASTA sequences only; no MIC data.

### (e) Priority-pathogen peptide coverage

**Alert thresholds (Phase 1 `match.py` / `config.py`):**

The resistance threshold is a configurable setting. Phase 1 production reports
(e.g., `alert_20261230_091427.md`) were generated at **25%** — the working level
that surfaces pathogens with clinically meaningful resistance. The Phase 1 code
default (`DEFAULT_RESISTANCE_THRESHOLD`) is **50%**, which selects a smaller
critical tier. The other rules are fixed: minimum 100 isolates per country-year
row (`DEFAULT_MIN_ISOLATES = 100`), aggregated over the most recent 3 years of
data (GLASS covers 2018–2020), one antibiotic at a time (not pooled).

The 25% table below matches the Phase 1 report exactly: same 5 pathogens,
same triggering antibiotics, same resistance percentages.

**25% working level — 5 pathogens** (`data/peptide_coverage.csv`):

| Pathogen | Triggering antibiotic(s) | Species peptides | Species w/ MIC | Genus peptides | Genus w/ MIC |
|----------|--------------------------|-----------------|---------------|---------------|-------------|
| *Acinetobacter baumannii* | Doripenem 62.0% (384 iso), Imipenem 58.3% (40,030 iso), Gentamicin 57.5% (31,245 iso), Meropenem 56.2% (40,819 iso), Amikacin 45.9% (35,002 iso) | 137 | 107 | 172 | 138 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% (12,188 iso) | 6 | 4 | 10 | 7 |
| *Escherichia coli* | Ampicillin 48.6% (4,327,811 iso), Levofloxacin 28.5% (2,018,525 iso), TMP/SMX 26.4% (2,153,258 iso) | 2,178 | 1,877 | 2,179 | 1,877 |
| *Salmonella* | Ciprofloxacin 28.3% (39,301 iso) | 514 | 443 | 514 | 443 |
| *Klebsiella pneumoniae* | TMP/SMX 26.4% (367,217 iso) | 304 | 254 | 367 | 306 |

**50% critical tier — 2 pathogens** (`data/peptide_coverage_50.csv`):

| Pathogen | Triggering antibiotic(s) | Species peptides | Species w/ MIC | Genus peptides | Genus w/ MIC |
|----------|--------------------------|-----------------|---------------|---------------|-------------|
| *Acinetobacter baumannii* | Doripenem 62.0% (384 iso), Imipenem 58.3% (40,030 iso), Gentamicin 57.5% (31,245 iso), Meropenem 56.2% (40,819 iso) | 137 | 107 | 172 | 138 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% (12,188 iso) | 6 | 4 | 10 | 7 |

---

## Open questions

1. **How to rank when MIC is missing.** At 25%, coverage gaps by pathogen:
   *A. baumannii* 30 species / 34 genus peptides lack MIC;
   *N. gonorrhoeae* 2 / 3; *E. coli* 301 / 302; *Salmonella* 71 / 71;
   *K. pneumoniae* 50 / 61. Possible approaches: categorical activity flag only,
   predicted MIC from sequence models, or a flag column indicating "activity
   confirmed, MIC not quantified".

2. **What counts as the current resistance profile.** Phase 1 GLASS data ends
   2020; Phase 4 resistance-clock data ends 2019. Both are substantially stale.
   The pipeline needs a defined update policy: either re-ingest fresh GLASS
   exports on each run, or accept the existing data as a fixed baseline and note
   its vintage in every report.

3. **Run cadence.** DRAMP 4.0 was published via Figshare on 2024-10-15. APD6
   (reported by the APD homepage as of Jan 1, 2026) has 6,309 peptides vs. 3,167
   in the Phase 1 cache — a Sep 2020 snapshot. A quarterly re-ingest cadence would
   catch APD updates; monthly would reduce lag for new PubMed papers (~350/month
   in 2026 by E-utilities count).

4. **Literature monitoring scope.** PubMed E-utilities confirms ~4,176 AMP papers
   for 2026 alone. Whether to monitor PubMed/bioRxiv for pre-publication peptides
   (and how to parse sequences from abstracts) is an unresolved design question.
   It is a significant engineering addition and may not justify the effort if
   database refresh latency is acceptable.

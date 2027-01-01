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

The `Activity` field is categorical only (e.g., "Antimicrobial, Antibacterial,
Anti-Gram+").

Parseable numeric MIC (regex `MIC[=:≤≥<>]<number><unit>`) in DRAMP:

| Field searched | Rows with MIC | Dominant units |
|----------------|--------------|----------------|
| Target_Organism | 2,265 | µg/ml, µM, mg/L, nM |
| Comments | 12 | µg/ml |
| Either (deduplicated) | 2,269 | — |

APD provides FASTA sequences only; no MIC data.

### (e) Priority-pathogen peptide coverage

One pathogen in the Phase 1 resistance table has weighted resistance ≥ 25%:
**Acinetobacter** at 47.2%.

| Match level | Unique peptides | With numeric MIC |
|-------------|----------------|-----------------|
| Species (*A. baumannii*) | 137 | 107 |
| Genus (*Acinetobacter*) | 172 | 138 |

Full table saved to `data/peptide_coverage.csv`.

---

## Open questions

1. **How to rank when MIC is missing.** 35 genus-level peptides (172 − 137) and
   30 species-level peptides (137 − 107) lack a parseable numeric MIC. Possible
   approaches: categorical activity flag only, predicted MIC from sequence
   models, or a flag column indicating "activity confirmed, MIC not quantified".

2. **What counts as the current resistance profile.** Phase 1 GLASS data ends
   2020; Phase 4 resistance-clock data ends 2019. Both are substantially stale.
   The pipeline needs a defined update policy: either re-ingest fresh GLASS
   exports on each run, or accept the existing data as a fixed baseline and note
   its vintage in every report.

3. **Run cadence.** DRAMP 3.0 was published Jan 2022 and has not announced a
   newer major release. APD updated to APD6 by Jan 2026 (6,309 peptides vs.
   3,167 in the Phase 1 cache). A quarterly re-ingest cadence would catch APD
   updates; monthly would reduce lag for new PubMed papers (~350/month in 2026
   by E-utilities count).

4. **Literature monitoring scope.** PubMed E-utilities returns ~4,176 AMP papers
   for 2026 alone. Whether to monitor PubMed/bioRxiv for pre-publication peptides
   (and how to parse sequences from abstracts) is an unresolved design question.
   It is a significant engineering addition and may not justify the effort if
   database refresh latency is acceptable.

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

### (d) DRAMP fields, numeric MIC, and the parsed MIC table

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

APD provides FASTA sequences only; no MIC data.

**`parse_mic.py`** parses `Target_Organism` into `data/peptide_mic.csv`
(13,795 rows; gitignored). Parsing rules:

- One row per organism per peptide (first MIC occurrence kept; deduped on
  normalised species name).
- **Unit conversions:** `µg/ml`, `µg/mL`, `ug/ml` → µg/mL as-is; `mg/L` → µg/mL
  directly (1:1); `mg/ml` → ×1000; `ng/ml` → ÷1000; `µM`, `µmol/L`, `uM`,
  `microM` → µg/mL using MW estimated from sequence (sum of average residue
  masses + 18.015 Da for water); `nM` → same × 10⁻³; `mM` → same × 10³;
  `pmol/mL` → treated as nM.
- **No sequence** → molar unit left unconverted (`parse_status = no_sequence`).
- **Ranges** (e.g., `2-8 µg/ml`): `mic_low` and `mic_high` stored separately;
  `mic_ug_per_ml` is the geometric mean, noted in `conversion_note`.
- **Inequality operators** (`>`, `<`, `≤`, `≥`): stored in `mic_operator`; value
  is computed for `mic_ug_per_ml` but must not be used for ranking.
- **Unconvertible units** (`AU/µg`, activity zones, IC50, LD50, etc.):
  `parse_status = unit_not_convertible`; row retained.
- **Failed parses**: `parse_status = unparsed`; row retained, never dropped.

Parse summary for the Phase 1 DRAMP cache:

| Status | Rows |
|--------|------|
| parsed | 13,441 |
| unparsed | 338 |
| unit_not_convertible | 6 |
| no_sequence | 10 |

Top unit variants found: `μM` (3,508), `µM` (3,375), `µg/ml` (2,993),
`μg/ml` (2,023), `μg/mL` (323), `mg/L` (184), `nM` (124), `uM` (107).

Top 5 unparsed patterns (organism text where MIC was detected but could not be
fully parsed): `Pseudomonas aeruginosa` (28 rows, MIC in adjacent text segment),
`Escherichia coli Top 10` (21), `Escherichia coli NCTC 9001` (20),
`Escherichia coli` (15), `Staphylococcus aureus` (11).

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

**25% working level — 5 pathogens** (`data/peptide_coverage.csv`, from `coverage.py`):

The "Species w/ MIC (old)" column uses the original broad method: any peptide
whose `target_organisms` string contains the pathogen name AND any MIC pattern
anywhere in that string. The "Species w/ MIC (exact)" column uses `parse_mic.py`:
only peptides where the MIC was explicitly measured against that organism in a
parsed row.

| Pathogen | Triggering antibiotic(s) | Species peptides | Species w/ MIC (old) | Species w/ MIC (exact) |
|----------|--------------------------|-----------------|----------------------|------------------------|
| *Acinetobacter baumannii* | Doripenem 62.0%, Imipenem 58.3%, Gentamicin 57.5%, Meropenem 56.2%, Amikacin 45.9% | 137 | 107 | 80 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% | 6 | 4 | 5 |
| *Escherichia coli* | Ampicillin 48.6%, Levofloxacin 28.5%, TMP/SMX 26.4% | 2,178 | 1,877 | 1,908 |
| *Salmonella* | Ciprofloxacin 28.3% | 514 | 443 | 434 |
| *Klebsiella pneumoniae* | TMP/SMX 26.4% | 304 | 254 | 288 |

The exact-organism counts differ because the old method counted any peptide
with a co-occurring MIC elsewhere in the same string; the new parser attributes
each MIC to the specific organism it was measured against. Additionally, `parse_mic.py`
catches abbreviated names (`E. coli`, `K. pneumoniae`) that the old literal
substring match missed, explaining the increases for those two pathogens.

**50% critical tier — 2 pathogens** (`data/peptide_coverage_50.csv`):

| Pathogen | Triggering antibiotic(s) | Species peptides | Species w/ MIC (old) | Species w/ MIC (exact) |
|----------|--------------------------|-----------------|----------------------|------------------------|
| *Acinetobacter baumannii* | Doripenem 62.0%, Imipenem 58.3%, Gentamicin 57.5%, Meropenem 56.2% | 137 | 107 | 80 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% | 6 | 4 | 5 |

---

## Open questions

1. **How to rank when MIC is missing.** Using exact-organism counts from
   `parse_mic.py`: *A. baumannii* has 57 species-level peptides without a
   confirmed MIC (137 − 80); *N. gonorrhoeae* 1 (6 − 5); *E. coli* 270
   (2,178 − 1,908); *Salmonella* 80 (514 − 434); *K. pneumoniae* 16 (304 − 288).
   Possible approaches: categorical activity flag only, predicted MIC from
   sequence models, or a flag column indicating "activity confirmed, MIC not
   quantified against this organism specifically".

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

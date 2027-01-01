# Phase 5: Living AMP Pipeline

## Purpose

This phase ranks published peptides in DRAMP 4.0 and APD that have a usable MIC
by potency against five drug-resistant priority pathogens, then filters by hemolysis
safety, to give labs a shortlist of candidates worth testing.

Thousands of AMPs appear in the literature, but most are never followed up. This
pipeline cross-references existing published MIC and hemolysis data to identify
the minority that are both potent and with no hemolysis signal in human red blood
cells, without generating new experimental data. Labs can use the shortlist to decide
what to test next instead of scanning hundreds of papers by hand.

## Status

Static shortlist built (v0.5.0). Refresh cadence and between-run diff reports are
not yet built. Outputs are shortlists for expert review, not clinical or policy
recommendations.

---

## Results

Counts from `data/peptide_scores.csv` (DRAMP 4.0 + APD Sep 2020 cache,
five priority pathogens, 25% resistance threshold).

### Potency tiers per pathogen

| Pathogen | Tier A | Tier B | Tier C | Unranked |
|----------|--------|--------|--------|----------|
| *Acinetobacter baumannii* | 2 | 36 | 30 | 8 |
| *Escherichia coli* | 1 | 629 | 1,052 | 128 |
| *Klebsiella pneumoniae* | 0 | 90 | 167 | 40 |
| *Neisseria gonorrhoeae* | 0 | 2 | 5 | 1 |
| *Salmonella enterica* | 0 | 195 | 165 | 60 |

Tier A = MIC ≤ 8 µg/mL on a resistant strain; Tier B = MIC ≤ 8 µg/mL on a
standard strain; Tier C = MIC > 8 µg/mL; Unranked = no exact-operator MIC.

### Safety class for tier A+B peptides (human RBC only for shortlist)

| Pathogen | Selective | Probable | Sel(nh) | Prob(nh) | Hemolytic | Unclear | Uncl(data) | No data |
|----------|-----------|----------|---------|----------|-----------|---------|------------|---------|
| *A. baumannii* | 21 | 1 | 0 | 1 | 0 | 3 | 6 | 6 |
| *E. coli* | 90 | 14 | 10 | 6 | 2 | 33 | 87 | 388 |
| *K. pneumoniae* | 7 | 0 | 3 | 4 | 0 | 2 | 9 | 65 |
| *N. gonorrhoeae* | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| *S. enterica* | 38 | 12 | 4 | 0 | 1 | 13 | 11 | 116 |

Sel(nh) / Prob(nh) = Selective or Probable based on non-human RBC data (excluded
from shortlist). Uncl(data) = hemolysis data exist but no qualifying point or HC50.

### Shortlist

183 peptide-pathogen pairs out of 955 (124 distinct peptide sequences out of 688),
because the same peptide can qualify for more than one pathogen.

| Pathogen | Shortlist pairs | Distinct sequences | Non-human RBC (excluded) |
|----------|-----------------|--------------------|--------------------------|
| *A. baumannii* | 22 | 22 | 1 |
| *E. coli* | 104 | 104 | 16 |
| *K. pneumoniae* | 7 | 7 | 7 |
| *N. gonorrhoeae* | 0 | 0 | 0 |
| *S. enterica* | 50 | 50 | 4 |
| **Total** | **183** | **124** | **28** |

Full ranked lists are in `data/report_peptides.md` (gitignored; regenerate with
`python score.py`).

---

## Limitations

- MIC values and hemolysis measurements come from different laboratories using
  different assay conditions. Numbers from different papers are not strictly
  comparable.
- About 20% of the peptide database has a usable MIC against any priority pathogen.
  The remaining 80% cannot be scored for potency.
- Among the 955 tier A+B peptides, most have no hemolysis data at all ("No data"
  class). Absence of hemolysis data is not absence of toxicity.
- Molar-unit MIC and HC50 values are converted using MW estimated from the amino
  acid sequence. Non-standard residues or chemical modifications will cause errors.
- The shortlist uses human red-blood-cell hemolysis only. Peptides with data only
  from non-human species are listed separately and excluded.
- Cytotoxicity (IC50 against cell lines) is recorded in the output but is not used
  in the safety class or shortlist decision.
- No stability, synthesis cost, in-vivo efficacy, or formulation data are included.
- *Neisseria gonorrhoeae* has no shortlist peptides: the two tier B peptides both
  lack hemolysis data.
- Data sources are DRAMP 4.0 (published 2024-10-15) and APD (September 2020 cache).
  DBAASP was not accessible. Newer database releases are not included.
- The "living" part — automatic refresh on database updates and between-run diff
  reports — is not yet built.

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
(12,352 rows in v2; gitignored). `data/fuzzy_merges.csv` logs all 38 fuzzy
species corrections. Parsing rules:

- **Organism normalisation:** `organism_species` is normalised to genus +
  epithet only (two words). Strain identifiers, ATCC numbers, subspecies and
  serovar labels are moved to `strain_note`. Salmonella serovars (typhimurium,
  enteritidis, etc.) are mapped to *Salmonella enterica*; serovar recorded in
  `strain_note`.
- **Abbreviation expansion (data-driven):** One-letter genus abbreviations
  (`S. aureus`, `E. coli`, etc.) are resolved by building a lookup from all
  full binomials in the DRAMP data. Only genera appearing ≥ 5 times with that
  epithet are kept (removes one-off data-entry errors such as the 3 occurrences
  of "Streptococcus aureus" in DRAMP). Genus typo variants within edit distance
  2 of each other are merged to the most-frequent spelling before counting.
  If exactly one genus remains → resolve. If more than one → keep as "X. epithet
  (genus unresolved)" and do not count toward any pathogen. 96 abbreviations
  resolved; 80+ left unresolved.
- **Fuzzy matching (5 targets only):** After normalisation, species names within
  edit distance ≤ 2 of any of the 5 priority target species are mapped to the
  canonical name. 38 fuzzy merges found: `Klebsiella pneumonia` → *K. pneumoniae*
  (d=1, 22 rows), `Acinetobacter baumanii` → *A. baumannii* (d=1, 6 rows),
  `Eshchericia coli` → *E. coli* (d=2, 8 rows), `Neisseria gonorrhoeoe` →
  *N. gonorrhoeae* (d=1, 1 row), `Klebsiella pneumoniaee` → *K. pneumoniae*
  (d=1, 1 row). No fuzzy matching for non-target genera.
- One row per organism per peptide (first MIC occurrence; deduped on normalised
  species name).
- **Unit conversions:** `µg/ml`, `µg/mL`, `ug/ml` → µg/mL as-is; `mg/L` →
  µg/mL directly (1:1); `mg/ml` → ×1000; `ng/ml` → ÷1000; `µM`, `µmol/L`,
  `uM`, `microM` → µg/mL using MW estimated from sequence (sum of average
  residue masses + 18.015 Da for water); `nM` → same × 10⁻³; `mM` → same ×
  10³; `pmol/mL` → treated as nM.
- **No sequence** → molar unit left unconverted (`parse_status = no_sequence`).
- **Ranges** (e.g., `2-8 µg/ml`): `mic_low` and `mic_high` stored; `mic_ug_per_ml`
  is the geometric mean, noted in `conversion_note`.
- **Inequality operators** (`>`, `<`, `≤`, `≥`): stored in `mic_operator`; computed
  for `mic_ug_per_ml` but must not be used for ranking.
- **Unconvertible units** (`AU/µg`, etc.): `parse_status = unit_not_convertible`.
- **Failed parses**: `parse_status = unparsed`; row retained, never dropped.

Parse summary (v2, Phase 1 DRAMP cache):

| Status | Rows |
|--------|------|
| parsed | 11,998 |
| unparsed | 338 |
| unit_not_convertible | 6 |
| no_sequence | 10 |

Top unit variants: `μM` (3,150), `µM` (3,120), `µg/ml` (2,740), `μg/ml`
(1,614), `μmol/L` (267), `mg/L` (168), `nM` (104), `uM` (104).

Top 5 unparsed patterns: `Pseudomonas aeruginosa` (28), `Escherichia coli Top
10` (21), `Escherichia coli NCTC 9001` (20), `Escherichia coli` (15),
`Staphylococcus aureus` (11).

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

Columns: species peptides = total (from `coverage.py`, broad string search);
"old exact" = v1 `parse_mic.py` exact-organism counts; "new exact" = v2 (this version).

| Pathogen | Triggering antibiotic(s) | Species peptides | Old exact | New exact |
|----------|--------------------------|-----------------|-----------|-----------|
| *Acinetobacter baumannii* | Doripenem 62.0%, Imipenem 58.3%, Gentamicin 57.5%, Meropenem 56.2%, Amikacin 45.9% | 137 | 80 | 87 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% | 6 | 5 | 8 |
| *Escherichia coli* | Ampicillin 48.6%, Levofloxacin 28.5%, TMP/SMX 26.4% | 2,178 | 1,908 | 1,890 |
| *Salmonella enterica* | Ciprofloxacin 28.3% | 514 | 434 | 423 |
| *Klebsiella pneumoniae* | TMP/SMX 26.4% | 304 | 288 | 305 |

Changes from old to new exact:
- *A. baumannii* +7: fuzzy matching catches "Acinetobacter baumanii" (d=1);
  "A. baumannii" now resolved via data-driven lookup.
- *N. gonorrhoeae* +3: "Neisseria gonorrhoeoe" caught by fuzzy (d=1); abbreviated
  "N. gonorrhoeae" now resolves via lookup.
- *E. coli* −18: v1 expanded "E."→Escherichia unconditionally; v2 expands only
  when the full binomial appears ≥5 times in DRAMP. A small number of "E. coli"
  abbreviations that appeared in entries with data-entry errors now go unresolved.
- *Salmonella enterica* −11: target changed from genus "Salmonella" (any Salmonella
  spp.) to species "Salmonella enterica". Serovar entries normalise to enterica,
  but "Salmonella bongori" and unresolved abbreviations are excluded.
- *K. pneumoniae* +17: fuzzy matching catches "Klebsiella pneumonia" (d=1, 22 rows)
  that v1 missed.

**50% critical tier — 2 pathogens** (`data/peptide_coverage_50.csv`):

| Pathogen | Triggering antibiotic(s) | Species peptides | Old exact | New exact |
|----------|--------------------------|-----------------|-----------|-----------|
| *Acinetobacter baumannii* | Doripenem 62.0%, Imipenem 58.3%, Gentamicin 57.5%, Meropenem 56.2% | 137 | 80 | 87 |
| *Neisseria gonorrhoeae* | Ciprofloxacin 51.2% | 6 | 5 | 8 |

---

## Scoring (`score.py`)

`score.py` reads `data/peptide_mic.csv` and `data/peptide_tox.csv`, merges same-sequence
peptides across DRAMP and APD into one record per sequence per pathogen, assigns a potency
tier and a safety class, and produces a shortlist. Outputs: `data/peptide_scores.csv` and
`data/report_peptides.md` (both gitignored).

Config constants at the top of `score.py`:

| Constant | Value | Role |
|----------|-------|------|
| `MIC_CUTOFF` | 8.0 µg/mL | tiers A and B require best MIC ≤ this |
| `SI_SELECTIVE` | 10.0 | selectivity index threshold for "Selective" |
| `HEMOLYSIS_LOW_PCT` | 10.0 % | max lysis at ≥ best_MIC for "Probable" |

**Potency tier rules:**

| Tier | Criterion |
|------|-----------|
| **A** | Best exact (`=`) MIC ≤ `MIC_CUTOFF`, on a resistant strain |
| **B** | Best exact MIC ≤ `MIC_CUTOFF`, standard/unknown strain |
| **C** | Best exact MIC > `MIC_CUTOFF` |
| **Unranked** | No exact-operator MIC |

**Safety class rules** (from `data/peptide_tox.csv`, hemolysis rows; human RBC preferred):

| Class | Criterion |
|-------|-----------|
| **Selective** | Selectivity index (SI = HC50 / best_MIC) ≥ `SI_SELECTIVE`. Lower-bound HC50 (operator `>`) counts toward Selective. |
| **Probable** | No HC50 available, but at least one measured point shows ≤ `HEMOLYSIS_LOW_PCT`% lysis at a concentration ≥ best_MIC. |
| **Hemolytic** | HC50 ≤ best_MIC (exact or upper-bound), OR any measured point shows ≥ 50% lysis at concentration ≤ best_MIC. |
| **Unclear** | HC50 exists (exact or bound) but SI falls between 1× and `SI_SELECTIVE`× best_MIC; no conclusion possible. |
| **No data** | No numeric hemolysis data in `data/peptide_tox.csv` for this peptide. Absence of data is **not** absence of toxicity. |

`cytotoxicity_ic50_ug_ml` (lowest IC50 across cell lines) is recorded as an extra information
column but is **not** used in safety_class assignment.

**Shortlist** = tier A or B AND safety_class Selective or Probable. Ranked by safety_class
(Selective first), then SI descending, then best_MIC ascending.

**Safety class rules** updated in v3 (`parse_tox.py` fix + `score.py` v3):

- **Selective / Probable require human-RBC data.** If HC50 or pct-hemolysis points
  come from non-human or unknown species, the class becomes
  **Selective (non-human RBC)** or **Probable (non-human RBC)**.
  These are recorded in `peptide_scores.csv` but excluded from the shortlist.
  A separate table in `report_peptides.md` lists them.
- **MHC note.** Rows where the winning HC50 comes from an MHC (Minimum Hemolytic
  Concentration) measure are labelled `hc50_source = MHC` in `peptide_scores.csv`.
  MHC is typically lower than the true HC50, so SI values from MHC are conservative
  (true SI is likely higher).
- **`potency_rank`** replaces the old `rank` column (1..n per pathogen, potency order).
- **`shortlist_rank`** is added: 1..n within each pathogen for shortlist rows only,
  ordered by safety_class Selective first, then selectivity_index descending, then
  best_MIC ascending.

- **Unclear (data, not low):** new class (v4). Reserved for peptides that have at
  least one parsed hemolysis row but do not qualify as Selective, Probable, Hemolytic,
  or Unclear. Typical case: a measured lysis percentage > 10% (too high for Probable)
  but < 50% (not Hemolytic), with no HC50 available. **"No data"** is now reserved
  strictly for peptides with zero parsed hemolysis rows. Not in the shortlist.
- **Percent ranges** in `cell_text` (e.g. `"20.6-32.0% hemolysis"`): the upper end
  (32.0) is used for Probable and Hemolytic classification (conservative choice).

**Tier A+B counts by safety class** (DRAMP 4.0, 25% threshold, v4):

| Pathogen | Selective | Probable | Sel(non-hRBC) | Prob(non-hRBC) | Hemolytic | Unclear | Uncl(data) | No data |
|----------|-----------|----------|---------------|----------------|-----------|---------|------------|---------|
| *Acinetobacter baumannii* | 21 | 1 | 0 | 1 | 0 | 3 | 6 | 6 |
| *Neisseria gonorrhoeae* | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 |
| *Escherichia coli* | 90 | 14 | 10 | 6 | 2 | 33 | 87 | 388 |
| *Salmonella enterica* | 38 | 12 | 4 | 0 | 1 | 13 | 11 | 116 |
| *Klebsiella pneumoniae* | 7 | 0 | 3 | 4 | 0 | 2 | 9 | 65 |

**Shortlist sizes (human RBC, tier A/B, v4):**

| Pathogen | Shortlist | Non-human RBC (excluded) |
|----------|-----------|--------------------------|
| *Acinetobacter baumannii* | 22 | 1 |
| *Neisseria gonorrhoeae* | 0 | 0 |
| *Escherichia coli* | 104 | 16 |
| *Salmonella enterica* | 50 | 4 |
| *Klebsiella pneumoniae* | 7 | 7 |

**DRAMP02403 status (v4):** Tier A, *Escherichia coli*, `safety_class = Unclear (data, not low)`,
`shortlist = False`. In v2 this peptide was `Probable / shortlist = True` because
the ± bug captured 7% lysis; v3 fixed the bug (true mean 32%) giving "No data" (wrong —
there is data). v4 correctly returns "Unclear (data, not low)": 32% lysis at 50 µg/mL
is above the 10% Probable threshold but below the 50% Hemolytic threshold, and no
HC50 is available.

The report (`data/report_peptides.md`) carries a full disclaimer: MIC and hemolysis
values come from different labs and methods; percent-hemolysis HC50 is an interpolation
estimate; molar conversions use MW from sequence; red-blood-cell species differ between
studies; peptides with No data are not shown as safe.

---

## Open questions

1. **How to rank when MIC is missing.** Using exact-organism counts from v2
   `parse_mic.py`: *A. baumannii* has 50 species-level peptides without a
   confirmed MIC (137 − 87); *N. gonorrhoeae* 0 (all 6 species-peptides have
   an exact MIC — but 3 of the 6 were fuzzy-matched); *E. coli* 288 (2,178 −
   1,890); *Salmonella enterica* 91 (514 − 423); *K. pneumoniae* 0 vs species
   count of 304 (305 exact-MIC includes fuzzy corrections). Possible approaches:
   categorical activity flag only, predicted MIC from sequence models, or a
   flag column indicating "activity confirmed, MIC not quantified against this
   organism specifically".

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

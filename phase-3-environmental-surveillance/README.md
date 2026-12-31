# Phase 3: Environmental Surveillance

## Purpose

Join resistance data from multiple surveillance streams — clinical, animal, food, and environmental — into a unified dataset that feeds the Phase 1 risk model. Sources span whole-genome sequencing isolate metadata (NCBI Pathogen Detection), phenotypic AST data (NARMS, EFSA/ECDC), and metagenomic resistance-gene abundance (Munk et al. global sewage study).

See [SOURCES.md](SOURCES.md) for exact download URLs, file sizes, and coverage details for each dataset.

## Status

Prototype v0.3.0

## Known gaps

- Salmonella food data (Annex A.3) is published as a PDF; structured data not extracted.
- No human E. coli resistance annex exists in the EFSA/ECDC 2023–2024 publication.
- Sewage gene clusters are PanRes IDs; mapping to drug classes requires `panres_metadata_fixed.csv`, which is not published in Zenodo.
- The human-versus-animal correlation result covers 15–17 countries depending on drug, and is a Spearman correlation only — not a causal finding.
- NCBI Pathogen Detection (WGS isolate metadata) and US NARMS data are listed in SOURCES.md but not yet integrated.

## Results

`compare.py` joins EFSA/ECDC 2024 Salmonella country-level data for four drugs
(ampicillin, ciprofloxacin, tetracycline, cefotaxime) across human isolates and
three poultry hosts (broilers, laying hens, turkeys; pigs and cattle had no 2024
data in the harmonized file).

Countries retained after the ≥30 tested filter: 17 for ampicillin and
ciprofloxacin, 15–16 for tetracycline and cefotaxime.

Spearman correlations between animal pooled %R and human %R:

| Drug | n | rho | p |
|---|---|---|---|
| ciprofloxacin | 17 | 0.57 | 0.018 |
| ampicillin | 17 | 0.12 | 0.65 |
| tetracycline | 15 | −0.15 | 0.60 |
| cefotaxime | 16 | −0.28 | 0.29 |

Ciprofloxacin shows a moderate positive cross-country correlation (rho = 0.57,
p = 0.018). No significant association was found for the other three drugs.

## Limitations

**Correlation is not causation.** This analysis compares country-level resistance
percentages. A positive correlation between animal and human resistance rates does
not establish that animals are the source of human infections. Confounders include
antibiotic use patterns, human travel, and environmental contamination.

**Pooled animal side mixes hosts.** The animal estimate sums broilers, laying hens,
and turkeys. These hosts differ in antibiotic use and sampling intensity. Pigs and
cattle had no 2024 data in the harmonized file (they appear only in 2023 annexes)
and are therefore absent from this analysis.

**No food data.** Annex A.3 of the EFSA/ECDC report covers food isolates but is
published as a PDF; structured data are not yet extracted.

**No environmental data (EFSA comparison).** Sewage metagenomics data are now
harmonized (see section below) but are not in percent-resistant units and cannot
be directly compared with EFSA/ECDC phenotypic resistance rates.

## E. coli data coverage (EFSA/ECDC 2023–2024)

Annex C of Zenodo record 17950222 is the only machine-readable E. coli file in
this publication. It contains indicator *E. coli* from live food-producing animals
(pigs 2023, calves 2023, broilers 2024, turkeys 2024) and from imported meat at
Border Control Posts (pig meat 2023, bovine meat 2023, broiler meat 2024, turkey
meat 2024). `harmonize_ecoli.py` produces `data/ecoli_harmonized.csv` (2,325 rows,
15 antibiotics, 0 duplicate keys).

No human-side E. coli annex exists in this publication. The human comparison
(`compare_ecoli.py`) cannot be computed and has not been written.

**No human E. coli resistance data.** Zenodo 17950222 (EFSA/ECDC 2023–2024 EU
Summary Report annexes) contains no human indicator *E. coli* resistance annex.
The ECDC Surveillance Atlas provides human *E. coli* data interactively; whether
it offers a machine-readable bulk download in an equivalent country × antibiotic
format was not verified. No substitute source has been used.

## Sewage metagenomics

`harmonize_sewage.py` produces `data/sewage_harmonized.csv` from the Global Sewage
Surveillance dataset (Munk et al. 2022, Nature Communications,
DOI: 10.1038/s41467-022-34312-7; data: Zenodo 10.5281/zenodo.14652833).

**What the data is.** Per-sample × per-gene-cluster antimicrobial resistance gene
(ARG) abundance from urban sewage metagenomes. 1,147 samples, 110 countries,
4,147 gene clusters (PanRes database), collection years 2016–2022.

**Abundance columns.**

- `abundance_raw` = `fragmentCountAln_adj_kb`: number of metagenomic read
  fragments aligned to a gene cluster, divided by the gene length in kilobases.
  This is a length-normalised read count (not percent resistant).

- `abundance_alr` = log₁₀(`abundance_raw` / (bacterial reads / 10⁶)): the
  Additive Log-Ratio (ALR) abundance relative to bacterial biomass, as computed
  by the paper's analysis notebook
  (`gs3_acquired_vs_FG/notebooks/Diversities_Abundances.ipynb`, cell 41):

      sampleSumsMeta['fragmentCountAln_bac'] /= 1e6
      countryALR = log10(sum_adj_kb / sum_bac_per_million)

  Bacterial reads come from `kingdom_motus_pad_agg_counts.csv` (mOTU-estimated
  bacterial reads per sample). Applied here at sample × gene-cluster granularity
  rather than country level. Rows where bacterial reads = ∞ (4 samples) have
  `abundance_alr = NaN`.

**What it can and cannot be compared with.**
Sewage ARG abundance measures gene presence in a community metagenome; it is not
a percent-resistant value from a clinical or food-safety isolate collection. It
cannot be directly compared with EFSA/ECDC percent-resistance figures from
Salmonella or E. coli surveillance. Country-level sewage abundance correlates with
antibiotic consumption patterns and human development index but does not translate
to infection risk without additional modelling.

**Gene cluster mapping.** `antibiotic_class_or_gene` values are PanRes gene cluster
IDs (e.g. `pan_1`). Mapping to antibiotic class names requires
`panres_metadata_fixed.csv` (used by the paper's notebook but not published in
Zenodo). No exact matches to the EFSA drug names (ampicillin, ciprofloxacin,
tetracycline, cefotaxime) are possible without that file; all 4,147 clusters are
therefore unmapped.

**Country overlap** (sewage = 113 countries; computed against `level=country` rows):

| EFSA stream | EFSA countries | Sewage overlap | Missing from sewage |
|---|---|---|---|
| Salmonella human | 29 | 27 | Cyprus, Romania |
| Salmonella animal | 32 | 29 | Cyprus, Romania, United Kingdom (Northern Ireland) |
| E. coli animal | 33 | 30 | Cyprus, Romania, United Kingdom (Northern Ireland) |
| E. coli food | 16 | 14 | Romania, United Kingdom (Northern Ireland) |

All missing countries are confirmed absent from the raw sewage data: 0 samples
carry country codes CY, CYP, RO, or ROU. NI codes in the sewage data are
Nicaragua (cities Managua, Matagalpa, Granada, Masaya, León), not Northern
Ireland.

Country names are normalised to match EFSA usage: Czech Republic → Czechia,
Macedonia → Republic of North Macedonia, USA → United States, Ivory Coast →
Cote d'Ivoire. Seven samples (6 labelled WA = Western Australia sub-national,
1 labelled WI = unrecognised code) had no valid ISO 3166-1 country and were
dropped (4,878 rows, not guessed).

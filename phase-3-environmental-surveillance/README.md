# Phase 3: Environmental Surveillance

## Purpose

Join resistance data from multiple surveillance streams — clinical, animal, food, and environmental — into a unified dataset that feeds the Phase 1 risk model. Sources span whole-genome sequencing isolate metadata (NCBI Pathogen Detection), phenotypic AST data (NARMS, EFSA/ECDC), and metagenomic resistance-gene abundance (Munk et al. global sewage study).

See [SOURCES.md](SOURCES.md) for exact download URLs, file sizes, and coverage details for each dataset.

## Status

Planning; first slice = Salmonella and E. coli, human versus animal and food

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

**No environmental data.** Wastewater and environmental metagenomics are planned
but not yet integrated.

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
The ECDC Surveillance Atlas provides human *E. coli* data interactively but does
not offer a machine-readable bulk download for this pathogen in an equivalent
country × antibiotic format. No substitute source has been used.

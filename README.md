# AMR System

A connected system for antimicrobial resistance (AMR) work. Thousands of antimicrobial peptides and small molecules have been found and stored, but no single system links them to what resistance looks like today. This repository builds that link, one phase at a time.

Drug-resistant infections kill over a million people a year and the antibiotic pipeline is thin. Antimicrobial peptides are a promising alternative, but tens of thousands have been reported and most are never followed up. This system pulls together resistance surveillance data and published peptide activity data, ranks the peptides that are both potent against today's resistant pathogens and with no hemolysis signal in human red blood cells, and gives labs a shortlist to test. It also models how to pay for new antibiotics fairly and tracks resistance trends over time. Nothing here is a clinical recommendation; all outputs are for expert review.

Author: Dhanashree Lokesh (ORCID 0000-0001-6976-6109), The Ohio State University, CFAES Microscopy Core.

## The five phases

| # | Folder | What it builds | Status |
|---|--------|----------------|--------|
| 1 | `phase-1-intelligence-layer` | Matching layer between resistance surveillance data and every known AMP and small molecule, with alerts | Prototype v0.1.0, published ([DOI 10.5281/zenodo.25797577](https://doi.org/10.5281/zenodo.25797577)) |
| 2 | `phase-2-economic-model` | Subscription-style payment model that separates antibiotic revenue from sales volume | [Prototype v0.2.0 ([DOI 10.5281/zenodo.25809575](https://doi.org/10.5281/zenodo.25809575)): GDP-proportional fair share for G7+EU27, plus a resistance-adjustment demonstration (16 of 31 countries have data)](phase-2-economic-model/README.md) |
| 3 | `phase-3-environmental-surveillance` | One resistance map joining hospital, soil, water, food and livestock data | [Prototype v0.3.0 ([DOI 10.5281/zenodo.25809603](https://doi.org/10.5281/zenodo.25809603)) — EFSA/ECDC Salmonella and E. coli (human, animal, imported meat) and Munk 2022 sewage metagenomics, harmonized](phase-3-environmental-surveillance/README.md) |
| 4 | `phase-4-resistance-clock` | Annual country-level resistance index with accountability tied to it | [Prototype v0.4.0 ([DOI 10.5281/zenodo.25856701](https://doi.org/10.5281/zenodo.25856701)): annual country resistance index for 23 countries 1999–2019 and a trend clock that does not beat a naive baseline](phase-4-resistance-clock/README.md) |
| 5 | `phase-5-living-amp-pipeline` | Screening of published AMPs against current resistance profiles (refresh not built yet) | Shortlist built, published ([DOI 10.5281/zenodo.25881664](https://doi.org/10.5281/zenodo.25881664)); refresh not built |

All outputs are shortlists and scenarios for expert review, not clinical or policy recommendations.

The phases stay in this order and none is dropped. We work on one at a time.

## Setup

```bash
cp .env.example .env     # add your Anthropic Console API key
```

Never commit `.env`. It is in `.gitignore`.

## Releases

- v0.1.0 — DOI [10.5281/zenodo.25797577](https://doi.org/10.5281/zenodo.25797577)
- v0.2.0 — DOI [10.5281/zenodo.25809575](https://doi.org/10.5281/zenodo.25809575)
- v0.3.0 — DOI [10.5281/zenodo.25809603](https://doi.org/10.5281/zenodo.25809603)
- v0.4.0 — DOI [10.5281/zenodo.25856701](https://doi.org/10.5281/zenodo.25856701)
- v0.5.0 — DOI [10.5281/zenodo.25881664](https://doi.org/10.5281/zenodo.25881664)

## Citing

See `CITATION.cff`. Each tagged release is archived on Zenodo and gets its own DOI.

## License

MIT for code (`LICENSE`). Written documents are CC BY 4.0.

## Running on the Console API

Every Claude call goes through `common/llm.py`, which reads `ANTHROPIC_API_KEY` from `.env`. Usage is billed to the Console account. Set a monthly spend limit in the Console before the first large run.

```bash
pip install -r requirements.txt
```

Run everything from the repository root.

## Check that it works

```bash
# Phase 2
cd phase-2-economic-model && pytest

# Phase 4
cd phase-4-resistance-clock && python test_clock.py

# Phase 5
cd phase-5-living-amp-pipeline && python test_parse_mic.py && python test_parse_tox.py && python test_score.py
```

Phase 1 and Phase 3 have no tests and need data downloads before they can run.

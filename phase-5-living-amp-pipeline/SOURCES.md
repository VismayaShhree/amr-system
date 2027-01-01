# Phase 5 Sources

## DRAMP

- **Full name:** Data Repository of Antimicrobial Peptides
- **Website:** http://dramp.cpu-bioinfor.org (URL not verified — Cloudflare blocks automated access)
- **File we hold:** `data/cache/dramp/dramp_general.xlsx` — 11,612 rows, fetched 2026-12-29
  via Figshare mirror DOI 10.6084/m9.figshare.27233508.v2 (file `general_amps.xlsx`).
  This Figshare article is titled "Peptides data of DRAMP database", published 2024-10-15.
  Phase 1's SOURCES.md identifies this file as belonging to **DRAMP 4.0**.
- **DRAMP 3.0 reference** (earlier version, not what we hold): Shi G et al.,
  *Nucleic Acids Res.* 2022 Jan 7;50(D1):D488–D496. PMID 34390348.
- **Current DRAMP website:** No newer release than DRAMP 4.0 was found as of 2026-12-31;
  direct download page returns HTTP 403 from automated clients.
- **Update cadence:** Major releases are infrequent. The Figshare snapshot (2024-10-15) is
  the current reference point.
- **Bulk download:** Available as xlsx via the Figshare mirror. The DRAMP website download
  page is Cloudflare-gated and requires a browser session.

## APD

- **Full name:** Antimicrobial Peptide Database
- **URL:** https://aps.unmc.edu/home (confirmed reachable 2026-12-31)
- **File we hold:** `data/cache/apd/apd_sequences.fasta` — 3,167 FASTA records, the
  September 2020 release (`APD_sequence_release_09142020.fasta`).
- **APD6 count (6,309 peptides as of Jan 1, 2026):** reported by the APD homepage
  (https://aps.unmc.edu/home), confirmed reachable via curl 2026-12-31. The page text
  states "As of Jan 1, 2026, the APD6 contained 6309 peptides". The exact bulk-download
  URL for APD6 was not verified programmatically.
- **Update cadence:** APD updates continuously; no fixed release schedule. The gap
  between the Sep 2020 cache (3,167) and APD6 (6,309) represents ~6 years of additions.
  A refresh would roughly double the APD peptide count.
- **MIC data:** The FASTA export contains sequences and names only — no MIC values.

## DBAASP

- **Full name:** Database of Antimicrobial Activity and Structure of Peptides
- **Homepage:** https://dbaasp.org (HTTP 200 confirmed reachable 2026-12-31)
- **File we hold:** `data/cache/dbaasp/dbaasp_peptides.json` — empty array `[]`.
  Phase 1 ingest attempted the REST API (`https://dbaasp.org/api/v2/peptides`);
  it returned HTTP 403 from non-browser clients (confirmed in Phase 1 SOURCES.md).
- **Open bulk download:** Not confirmed. The `/download-dataset` endpoint returned an
  empty HTTP body (HTTP 200, 0 bytes) without a browser session. Whether an open export
  exists cannot be determined without interactive browser access. Status: **blocked/unverified**.
- **Update cadence:** Unknown — no publicly stated release schedule found.
- **Coverage note:** Phase 1 SOURCES.md estimates approximately 15,000 AMP entries with
  structured MIC data. Its absence is a significant gap.

## PubMed (literature monitoring)

- **URL:** https://eutils.ncbi.nlm.nih.gov (E-utilities API, confirmed reachable 2026-12-31)
- **Relevance:** PubMed E-utilities confirms ~4,176 antimicrobial peptide papers
  dated to 2026 (query: `antimicrobial peptide`, date range 2026-01-01 to 2026-12-31;
  verified via esearch API call). The API is open; rate limit 3 req/s without an API key,
  10 req/s with one.
- **Use case:** Could feed a literature-monitoring step that fetches recent abstracts and
  flags newly reported sequences or MIC values for manual curation.

## Toxicity data (already in locally-held files)

Surveyed by `toxicity_coverage.py`. No new downloads required.

### DRAMP 4.0 (`data/cache/dramp/dramp_general.xlsx`)

Three columns carry hemolysis / cytotoxicity information:

| Column | Non-null rows | Rows with any tox keyword | Rows with numeric measurement |
|--------|--------------|--------------------------|-------------------------------|
| `Hemolytic_activity` | 11,605 | 8,275 | 2,044 |
| `Cytotoxicity` | 11,611 | 3,130 | 535 |
| `Comments` | 11,612 | 1,090 | 121 |

The `Hemolytic_activity` field is the primary source. It contains free text, often prefixed
with a `[Ref.PMID]` tag. Representative numeric formats:

- `HD50 = 11.6 μM against human red blood cells`
- `HC50 = 25 μM` (as a standalone value)
- `At 0.0625 mg/ml, induced 0.7% hemolysis in human RBCs`
- `EC50 = 1020 μM against blood type A human erythrocytes`
- `At 256 μg/mL, no signs of toxicity against human red blood cells`
- `IC50 = 1.5 mM in Hep2 cells`

The most common patterns are `HD50`/`HC50`/`EC50` with a numeric value and unit (µM, µg/mL).
Percentage hemolysis at a stated concentration also appears. Many entries are boilerplate:
"No hemolysis information or data found in the reference(s) presented in this entry."

The `Activity` column has 67 rows with categorical hemolysis labels
(e.g., "hemolytic against mammalian cells") but no numeric values.

**Coverage across 11,399 unique sequences** (DRAMP ∪ APD):

| Class | Sequences | % |
|-------|----------|---|
| Numeric toxicity/hemolysis measurement | 2,390 | 21.0% |
| Qualitative mention only (words) | 325 | 2.9% |
| No useful toxicity information | 8,684 | 76.2% |

**Overlap with exact-operator MIC peptides** (from `data/peptide_mic.csv`):

| Pathogen | w/ exact MIC | + numeric tox | + words tox | + no tox info |
|----------|-------------|--------------|------------|--------------|
| *Acinetobacter baumannii* | 68 | 54 | 1 | 13 |
| *Neisseria gonorrhoeae* | 7 | 0 | 0 | 7 |
| *Escherichia coli* | 1,682 | 785 | 110 | 787 |
| *Salmonella enterica* | 360 | 178 | 21 | 161 |
| *Klebsiella pneumoniae* | 257 | 188 | 7 | 62 |

### APD Sep 2020 (`data/cache/apd/apd_sequences.fasta`)

FASTA sequence data only. 8 of 3,167 FASTA header names contain a toxicity-related keyword
(cytotoxic, lytic, hemolysin) in the peptide name; there is no structured hemolysis or
cytotoxicity field.

### Parsing status

No numeric toxicity parser exists yet. The 10 raw examples above illustrate the format
diversity (HD50, HC50, EC50, % hemolysis, IC50 in Hep cells, etc.). A dedicated parser
would need to handle multiple assay types, multiple units, and prose-embedded values.

## bioRxiv (preprint monitoring)

- **URL:** https://www.biorxiv.org (URL not verified — returned HTTP 403 to curl)
- **Relevance:** bioRxiv hosts preprints including AMP discovery papers. An open API exists
  via the bioRxiv/medRxiv Content API, but access was not confirmed in this feasibility check.

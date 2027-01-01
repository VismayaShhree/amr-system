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

## bioRxiv (preprint monitoring)

- **URL:** https://www.biorxiv.org (URL not verified — returned HTTP 403 to curl)
- **Relevance:** bioRxiv hosts preprints including AMP discovery papers. An open API exists
  via the bioRxiv/medRxiv Content API, but access was not confirmed in this feasibility check.

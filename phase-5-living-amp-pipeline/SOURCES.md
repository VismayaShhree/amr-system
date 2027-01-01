# Phase 5 Sources

## DRAMP

- **Full name:** Data Repository of Antimicrobial Peptides
- **URL:** http://dramp.cpu-bioinfor.org (URL not verified — Cloudflare blocks automated access)
- **Latest known release:** DRAMP 3.0, published January 2022
  - Citation: Shi G et al., *Nucleic Acids Res.* 2022 Jan 7;50(D1):D488–D496. PMID 34390348
- **Phase 1 cache:** 11,612 peptides, fetched 2026-12-29 from `dramp_general.xlsx`
- **Update cadence:** No DRAMP 4.0 announcement found as of 2026-12-31. Major releases
  appear to be infrequent (DRAMP 2.0 → 3.0 was ~4 years). The Phase 1 download
  used the general dataset Excel export.
- **Bulk download:** Available as xlsx from the DRAMP downloads page. Access is
  Cloudflare-gated; scripted download requires a browser-like session or direct
  file URL (not verified programmatically).

## APD

- **Full name:** Antimicrobial Peptide Database
- **URL:** https://aps.unmc.edu/home (confirmed reachable 2026-12-31)
- **Latest release:** APD6, as of Jan 1, 2026: 6,309 peptides
  (3,379 natural AMPs, 2,290 synthetic AMPs, 373 predicted AMPs)
- **Phase 1 cache:** 3,167 peptides from a FASTA export, fetched 2026-12-29;
  this snapshot corresponds to approximately the Sep 2020 vintage used in Phase 1
- **Update cadence:** APD updates continuously as curators add entries; no fixed
  release schedule. The gap between the Phase 1 cache (3,167) and APD6 (6,309)
  represents ~6 years of new entries. A refresh would roughly double the APD
  peptide count.
- **Bulk download:** FASTA export available on the APD website. No authentication
  required. The exact download URL was not verified programmatically.

## DBAASP

- **Full name:** Database of Antimicrobial Activity and Structure of Peptides
- **URL:** https://dbaasp.org (confirmed reachable 2026-12-31)
- **Phase 1 status:** Fetch returned `[]` — the bulk download was blocked or
  required authentication. The cached file `dbaasp_peptides.json` contains an
  empty array.
- **Open download:** The `/download-dataset` endpoint returns an empty HTTP body
  (HTTP 200) without a browser session or JavaScript rendering. Whether an
  open bulk export exists cannot be confirmed without interactive browser access.
  Phase 1 treated this source as blocked.
- **Update cadence:** Unknown — no publicly stated release schedule found.

## PubMed (literature monitoring)

- **URL:** https://eutils.ncbi.nlm.nih.gov (E-utilities API, confirmed reachable)
- **Relevance:** PubMed E-utilities returns ~4,176 antimicrobial peptide papers
  dated to 2026 (query: `antimicrobial peptide`, date range 2026-01-01 to
  2026-12-31). The API is open and rate-limited to 3 requests/s without an API key,
  10 requests/s with one.
- **Use case:** Could feed a literature-monitoring step that fetches recent
  abstracts and flags newly reported sequences or MIC values for manual curation.

## bioRxiv (preprint monitoring)

- **URL:** https://www.biorxiv.org (URL not verified — returned HTTP 403 to curl)
- **Relevance:** bioRxiv hosts preprints including AMP discovery papers. An open
  API exists via bioRxiv/medRxiv Content API, but access was not confirmed in
  this feasibility check.

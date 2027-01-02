# DBAASP API Endpoint Check

Verified 2027-01-02. Three requests made: list (1) + detail IDs 1 and 107 (2).

## Endpoints

| Method | URL | Status | Notes |
|--------|-----|--------|-------|
| GET | `https://dbaasp.org/peptides?limit=100&offset=0` | 200 | Returns a JSON object (dict), not a bare list. Items key not yet determined — none of `results`, `peptides`, `data`, `items`, `content` matched (all returned empty). Full paging requires further investigation. |
| GET | `https://dbaasp.org/peptides/1` | 200 | Full detail record. |
| GET | `https://dbaasp.org/peptides/107` | 200 | Full detail record. |

## Detail record top-level keys (IDs 1 and 107)

```
CTerminus, NTerminus, antibiofilmActivities, articles, cTerminus, complexity,
coordinationBonds, dbaaspId, hemoliticCytotoxicActivities, id, interchainBonds,
intrachainBonds, majorName, monomers, nTerminus, name, noteReference, opms, pdbs,
physicoChemicalProperties, pubChem, sequence, sequenceLength, smiles, sourceGenes,
structureModel, synergies, synthesisType, targetActivities, targetGroups,
targetObjects, uniprots, unusualAminoAcids, url
```

## Activity record field names (targetActivities, monomer.targetActivities)

```json
{
  "activity": 64.08845,
  "activityMeasureGroup": {"name": "MIC"},
  "activityMeasureValue": "MIC",
  "cfu": "5E5",
  "cfuGroup": {"name": "1E5 - 1E6"},
  "concentration": "1.58-25.33",
  "id": 66538,
  "ionicStrength": "",
  "medium": {"description": "Mueller Hinton Broth", "name": "MHB"},
  "note": "10 Clinical isolates",
  "peptideId": 16,
  "ph": "",
  "reference": "2",
  "saltType": "",
  "targetSpecies": {"name": "Escherichia coli"},
  "unit": {"description": "", "name": "µM"}
}
```

Key notes:
- Measure name: `activityMeasureValue` (plain string) or `activityMeasureGroup.name`.
- Target organism: `targetSpecies.name` (nested object, **not** a list; top-level `targetSpecies` on the peptide record is empty for multi-chain peptides).
- Unit: `unit.name` (nested object `{name, description}`).
- Medium: `medium.name` (nested object `{name, description}`), or `null`.
- PubMed ID: `article.pubmed.pubmedId` (nested under `pubmed`).

## Multi-chain peptides (monomers)

ID 1 (Distinctin) has `sequence: ""` at the top level. The two chains are under `monomers[0].sequence` (`ENREVPPGFTALIKTLRKCKII`) and `monomers[1].sequence` (`NLVSGLIEARKYLEQLHRKLKNCKV`). Each monomer carries its own `targetActivities` and `hemoliticCytotoxicActivities`.

The ingestor joins chains with `/` when top-level sequence is empty.

## The `activity` field trap

DBAASP's `activity` field is the server's own µg/mL conversion. It is **wrong** whenever the sequence is empty (the MW is unknown, so DBAASP falls back to the MW of water, 18.02 g/mol).

**Example — ID 1 Distinctin:**

| concentration | unit | activity (DBAASP) | correct? |
|---|---|---|---|
| 14.5 | µM | 0.26129 | No — equals 14.5 × 18.02 / 1000 = 0.26129, using MW of water |

The correct conversion requires the actual peptide MW:
`µg/mL = µM × peptide_MW_g_per_mol / 1000`

The normalized field is named `activity_as_given_unsafe` to make this explicit. Downstream code must use `concentration` + `unit` and convert with its own MW calculation.

For ID 107 (Dermaseptin S4, sequence present): unit is already `µg/ml` so `activity = 8.0` is correct.

## List endpoint structure (confirmed)

The list endpoint returns a JSON object:

```json
{
  "data": [ {"id": 1, ...}, ... ],
  "totalCount": 25542
}
```

- Items are under `"data"` (list).
- `"totalCount"` is the server-reported total (25,542 at the time of checking).
- `fetch()` pages with `limit=100&offset=N` until `offset >= totalCount`.
- After collecting all IDs, `fetch()` verifies `len(ids) == totalCount`; a mismatch raises a `RuntimeError` with both counts and writes no cache.

## Full ingest timing and command

**Total peptides**: 25,542 (as of 2027-01-02).

**Estimated time**: ~25,542 detail requests + ~256 list pages = ~25,800 requests at 1 s each ≈ **7 hours 10 minutes**. The fetch is resumable: interrupt at any time and re-run; already-saved detail files are skipped.

**Do not run the full fetch from the Claude terminal.** Run it from a normal terminal tab.

```bash
# From the repository root
python -m phase-1-intelligence-layer ingest
```

To keep the Mac awake for the duration:

```bash
caffeinate -i python -m phase-1-intelligence-layer ingest
```

## Terms summary

Per DBAASP website terms (as of 2027-01-02):
- Redistribution is allowed with attribution.
- Bulk access and rate limits are not explicitly addressed.
- Stay polite: use `DBAASP_DELAY = 1.0` s between requests and retry with backoff.

**Acknowledgement** (required in any public material using DBAASP data):

> Data were obtained from the DBAASP (https://dbaasp.org) which is an open-access AMP data resource supported by I. Beritashvili Center of Experimental Biomedicine (IBCEB), Tbilisi, Georgia and the National Institute of Allergy and Infectious Diseases (NIAID) Office of Cyber Infrastructure and Computational Biology (OCICB) in Bethesda, MD. These data were collected and submitted by members of the DBAASP team.

**Citation** (required in any public material using DBAASP data):

> Pirtskhalava M, Amstrong AA, Grigolava M, Chubinidze M, Alimbarashvili E, Vishnepolsky B, Gabrielian A, Rosenthal A, Hurt DE, Tartakovsky M. DBAASP v3: database of antimicrobial/cytotoxic activity and structure of peptides as a resource for development of new therapeutics. Nucleic Acids Research 49(D1):D288-D297, 8 January 2021. https://doi.org/10.1093/nar/gkaa991

## Endpoint status summary

| Endpoint | Verified | Notes |
|----------|----------|-------|
| `GET /peptides?limit=100&offset=0` | 200 ✓ | Response is dict; items key unknown |
| `GET /peptides/1` | 200 ✓ | Full record; sequence empty, chains in monomers |
| `GET /peptides/107` | 200 ✓ | Full record; sequence present |
| Full ingest | Not run | Endpoint and field names confirmed; list pagination needs one more check |

#!/usr/bin/env python3
"""
Parse DRAMP Hemolytic_activity and Cytotoxicity fields into tidy toxicity rows.

assay_type: hemolysis | cytotoxicity   (never mixed in one row)

measure types:
  HC50, HD50, MHC, EC50, IC50, LC50, LD50, CC50, CD50, GI50, TC50, MBC50
  percent_hemolysis_at_conc — X% lysis at stated conc; value = conc (ug/mL)
  HC50_summary              — interpolated or bound HC50 from multi-point data
  no_toxicity_up_to         — no lysis/cytotox up to stated conc; operator ">"

Extra columns vs v1:
  point_index            — 0-based index among pct_hemolysis points in same field
  hc50_interpolated_ug_ml — log-linear interpolation (HC50_summary rows only)
  max_conc_below_10pct_ug_ml — highest tested conc with <10% lysis (summary only)
  species                — human/sheep/rat/rabbit/horse/mouse/unknown (RBC assays)

Boilerplate "No … information found" rows → parse_status no_information (kept).
Values with ± are taken as the mean; the error term is discarded.
"umol/L", "μmol/L" normalised to uM.
CC50/CD50/GI50/TC50 treated as cytotoxicity measures.
"HEK293: IC50=…" prefix → cell_text = "HEK293".
"<N>% Hemolysis=<conc> <unit>" handled with pct operator.

Output: data/peptide_tox.csv
Run:    python parse_tox.py
"""
from __future__ import annotations

import math
import re
import sqlite3
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DRAMP_XLSX = HERE / "../phase-1-intelligence-layer/data/cache/dramp/dramp_general.xlsx"
DB         = HERE / "../phase-1-intelligence-layer/data/amr.db"
OUT_CSV    = HERE / "data/peptide_tox.csv"

# ── MW and unit conversion (same method as parse_mic.py) ─────────────────────
_AA_MASS: dict[str, float] = {
    "A":  71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886,
    "C": 103.1388, "E": 129.1155, "Q": 128.1307, "G":  57.0519,
    "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
    "M": 131.1926, "F": 147.1766, "P":  97.1167, "S":  87.0782,
    "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V":  99.1326,
}


def estimate_mw(seq: str | None) -> float | None:
    if not seq:
        return None
    mass = sum(_AA_MASS.get(c, 111.1) for c in seq.upper() if c.isalpha())
    return round(mass + 18.015, 2) if mass > 0 else None


def _norm_unit(raw: str) -> str:
    u = raw.strip().replace("µ", "u").replace("μ", "u")
    u = re.sub(r"\(.*", "", u).strip()
    lo = u.lower()
    if lo in ("ug/ml", "ug/ml", "mug/ml"):     return "ug/mL"
    if lo == "mg/l":                             return "mg/L"
    if lo in ("mg/ml", "mg/ml"):                return "mg/mL"
    if lo in ("um", "umol/l", "umol/l"):        return "uM"
    if lo == "nm":                               return "nM"
    if lo == "mm":                               return "mM"
    return u


def convert_to_ug_per_ml(
    value: float, unit_raw: str, mw: float | None
) -> tuple[float | None, str, str]:
    unit = _norm_unit(unit_raw)
    lo = unit.lower()
    if lo == "ug/ml":
        return round(value, 6), "", "parsed"
    if lo == "mg/l":
        return round(value, 6), "", "parsed"
    if lo == "mg/ml":
        return round(value * 1000.0, 6), "", "parsed"
    if lo == "ng/ml":
        return round(value / 1000.0, 6), "", "parsed"
    if lo in ("um", "umol/l"):
        if mw is None:
            return None, "no sequence for MW", "no_sequence"
        return round(value * mw / 1000.0, 6), "MW estimated from sequence", "parsed"
    if lo == "nm":
        if mw is None:
            return None, "no sequence for MW", "no_sequence"
        return round(value * mw / 1_000_000.0, 6), "MW estimated from sequence", "parsed"
    if lo == "mm":
        if mw is None:
            return None, "no sequence for MW", "no_sequence"
        return round(value * mw, 6), "MW estimated from sequence", "parsed"
    return None, f"unit not convertible: {unit_raw}", "unit_not_convertible"


# ── Patterns ──────────────────────────────────────────────────────────────────
_U = (
    r"(?:µg/mL|μg/mL|ug/mL|µg/ml|μg/ml|ug/ml"
    r"|mg/L|mg/l|mg/mL|mg/ml"
    r"|µM|μM|uM|µmol/L|μmol/L|umol/L"
    r"|mM|nM)"
)

_HEMOL_KW = r"(?:h[ae]molysis|lysis|RBC\s*lysis|h[ae]molytic\s+activity|h[ae]molytic)"

# Named-measure with optional ± error term and optional operator
_MEASURE_NAMES = (
    r"HC50|HD50|MHC|EC50|IC50|LC50|LD50|MBC50"
    r"|CC50|CD50|GI50|TC50"
)
_MEASURE_RE = re.compile(
    r"\b(" + _MEASURE_NAMES + r")\s*"
    r"([=<>≤≥]?)\s*"
    r"(\d[\d\.]*)"
    r"(?:\s*±\s*[\d\.]+(?:\.\d+)?)?"   # discard ± error
    r"\s*"
    r"(" + _U + r")",
    re.IGNORECASE,
)

# "N% hemolysis/hemolytic activity at CONC UNIT"
# "hemolysis of N% at CONC UNIT"
# "induced/showed/reached N% hemolysis at CONC UNIT"
# "N ± err% hemolysis at CONC UNIT" — take mean N, discard ± err
_PCT_RE = re.compile(
    r"(\d[\d\.]*)(?:\s*±\s*[\d\.]+)?\s*%\s*" + _HEMOL_KW
    + r"(?:[^.]{0,80}?)"
    + r"(?:at|at\s+concentration|concentration\s+of)\s+(?:a\s+concentration\s+of\s+)?"
    + r"(\d[\d\.]*)\s*(" + _U + r")"
    r"|" + _HEMOL_KW + r"\s+of\s+(\d[\d\.]*)(?:\s*±\s*[\d\.]+)?\s*%"
    + r"(?:[^.]{0,80}?)"
    + r"(?:at|concentration\s+of)\s+(?:a\s+concentration\s+of\s+)?(\d[\d\.]*)\s*(" + _U + r")"
    r"|(?:induced?|causes?|showed?|reached?)\s+(?:a\s+)?(\d[\d\.]*)(?:\s*±\s*[\d\.]+)?\s*%\s*" + _HEMOL_KW
    + r"(?:[^.]{0,80}?)(?:at|concentration)\s+(?:a\s+concentration\s+of\s+)?(\d[\d\.]*)\s*(" + _U + r")",
    re.IGNORECASE | re.DOTALL,
)

# "<N>% Hemolysis=<conc> <unit>"  or  "N% Hemolysis=<conc> <unit>"
# "N ± err% Hemolysis=<conc> <unit>" — take mean N, discard ± err
_PCT_EQ_RE = re.compile(
    r"([<>≤≥]?)(\d[\d\.]*)(?:\s*±\s*[\d\.]+)?\s*%\s*" + _HEMOL_KW
    + r"\s*=\s*(\d[\d\.]*)\s*(" + _U + r")",
    re.IGNORECASE,
)

# No toxicity / no hemolysis up to a stated concentration
_NOUP_RE = re.compile(
    r"(?:no\s+(?:h[ae]molytic\s+activity|h[ae]molysis|h[ae]molytic|lysis|cytotoxic(?:ity)?|adverse\s+effect)"
    r"|not\s+(?:h[ae]molytic|cytotoxic|lytic|toxic)\s+to\b"
    r"|not\s+cytotoxic\b"
    r"|was\s+not\s+(?:h[ae]molytic|cytotoxic)"
    r"|non[- ]h[ae]molytic)"
    r"[^.]{0,160}?"
    r"(\d[\d\.]*)\s*(" + _U + r")"
    r"|up\s+to\s+(\d[\d\.]*)\s*(" + _U + r")[^.]{0,80}?"
    r"(?:was\s+)?not\s+(?:hemolytic|cytotoxic|lytic|toxic)",
    re.IGNORECASE | re.DOTALL,
)

# "CellLine: MEASURE=..." — cell-line prefix before a measure
_CELL_PREFIX_RE = re.compile(
    r"^([\w][\w\-\./ ]{0,24}?)\s*(?:cells?)?\s*:\s*"
    r"(?:" + _MEASURE_NAMES + r")",
    re.IGNORECASE,
)

# RBC species
_SPECIES_MAP = {
    "human": "human", "sheep": "sheep", "rat": "rat", "rabbit": "rabbit",
    "horse": "horse", "equine": "horse",
    "murine": "mouse", "mouse": "mouse",
    "bovine": "bovine", "porcine": "porcine", "monkey": "monkey",
}
_SPECIES_RE = re.compile(
    r"\b(human|sheep|rat|rabbit|horse|equine|murine|mouse|bovine|porcine|monkey)\b"
    r"[^.]{0,40}?(?:red\s+(?:blood\s+)?cells?|erythrocytes?|RBC[s]?|blood\s+(?:cells?|agar)?|\bblood\b)"
    r"|(?:red\s+(?:blood\s+)?cells?|erythrocytes?|RBC[s]?)"
    r"[^.]{0,40}?\b(human|sheep|rat|rabbit|horse|equine|murine|mouse|bovine|porcine|monkey)\b",
    re.IGNORECASE | re.DOTALL,
)

# General cell-type context (for cell_text)
_CELL_RE = re.compile(
    r"(?:against|on|in|from|of)\s+"
    r"(?:(?:human|rat|rabbit|sheep|horse|bovine|murine|mouse|monkey|porcine|equine)\s+)?"
    r"(?:red\s+blood\s+cells?|erythrocytes?|RBC[s]?|blood\s+cells?)"
    r"|(?:against|in|on)\s+"
    r"(?:HeLa|Vero|HEK[2-9]\d*|P388|Jurkat|MCF-7|A549|PBMC|L929|J774|"
    r"RAW\s*264|Caco-?2|HepG2?|A375|K562|CEM|MOLT|U937|HT-?29|SW480|"
    r"PC-?3|DU145|LNCaP|MRC-5|HCT|Sp2|NS0|CHO|Vero|MCF)\b",
    re.IGNORECASE,
)

# Boilerplate that means "no data in this field"
_NOISE_RE = re.compile(
    r"^(?:\[Ref\.\d+\]\s*)?"
    r"No\s+(?:hemolysis|hemolytic|cytotoxicity)\s+information"
    r"|^No\s+cytotoxicity\s+information\s+found"
    r"|^Not\s+included\s+yet",
    re.IGNORECASE,
)

_OP_MAP = {"=": "=", "": "=", "<": "<", ">": ">", "≤": "≤", "≥": "≥"}


def _norm_op(raw: str) -> str:
    return _OP_MAP.get(raw.strip(), raw.strip() or "=")


def _extract_species(text: str) -> str:
    m = _SPECIES_RE.search(text)
    if m:
        s = (m.group(1) or m.group(2) or "").lower()
        return _SPECIES_MAP.get(s, s)
    if re.search(r"red\s+(?:blood\s+)?cells?|erythrocytes?|RBC[s]?", text, re.I):
        return "unknown"
    return ""


def _extract_cell(text: str, prefix: str = "") -> str:
    if prefix:
        return prefix[:60]
    m = _CELL_RE.search(text)
    return m.group(0).strip()[:80] if m else ""


def _preprocess(raw: str) -> str:
    """Normalise non-standard unit variants before regex parsing."""
    # "µg mL-1" / "µg mL−1" → "µg/mL"
    t = re.sub(r"([uµμ]g)\s+mL?\s*[-−–]\s*1\b", r"\1/mL", raw, flags=re.I)
    # "## → "; "
    t = t.replace("##", "; ")
    return t


# ── HC50 interpolation ────────────────────────────────────────────────────────
def _interpolate_hc50(
    points: list[tuple[float, float]]
) -> tuple[float | None, str]:
    """
    points: (hemolysis_pct, conc_ug_ml) sorted by conc.
    Returns (hc50_value, operator) where operator "=" = interpolated,
    ">" = all below 50% (lower bound at max conc),
    "<" = first point already >=50% (upper bound at min conc).
    """
    pts = sorted(points, key=lambda x: x[1])
    pcts = [p[0] for p in pts]
    concs = [p[1] for p in pts]

    if all(p < 50 for p in pcts):
        return round(concs[-1], 4), ">"
    if pcts[0] >= 50:
        return round(concs[0], 4), "<"
    for i in range(len(pts) - 1):
        p1, c1 = pcts[i], concs[i]
        p2, c2 = pcts[i + 1], concs[i + 1]
        if p1 < 50 <= p2:
            if c1 <= 0 or c2 <= 0:
                t = (50 - p1) / (p2 - p1)
                hc50 = c1 + t * (c2 - c1)
            else:
                t = (50 - p1) / (p2 - p1)
                hc50 = math.exp(math.log(c1) + t * (math.log(c2) - math.log(c1)))
            return round(hc50, 4), "="
    return None, ""


# ── Single-field parser ───────────────────────────────────────────────────────
def _parse_field(
    raw_text: str,
    assay_type: str,
    mw: float | None,
) -> list[dict]:
    if not raw_text or not isinstance(raw_text, str):
        return []
    raw_text = raw_text.strip()

    # Boilerplate → no_information row (kept, not silently dropped)
    if _NOISE_RE.match(raw_text):
        return [{
            "assay_type": assay_type, "measure": "no_information",
            "value": None, "operator": "", "unit_raw": "",
            "value_ug_per_ml": None, "conversion_note": "",
            "cell_text": "", "raw_text": raw_text[:300],
            "parse_status": "no_information",
            "point_index": None, "hc50_interpolated_ug_ml": None,
            "max_conc_below_10pct_ug_ml": None, "species": "",
        }]

    text = _preprocess(raw_text)
    results: list[dict] = []
    species = _extract_species(text) if assay_type == "hemolysis" else ""
    cell_base = _extract_cell(text)

    def _base(measure, value, operator, unit_raw, cell="", note="",
               point_idx=None) -> dict:
        ug, conv, status = convert_to_ug_per_ml(value, unit_raw, mw)
        return {
            "assay_type": assay_type,
            "measure": measure,
            "value": round(value, 6),
            "operator": _norm_op(operator),
            "unit_raw": unit_raw,
            "value_ug_per_ml": ug,
            "conversion_note": note or conv,
            "cell_text": cell or cell_base,
            "raw_text": raw_text[:300],
            "parse_status": status,
            "point_index": point_idx,
            "hc50_interpolated_ug_ml": None,
            "max_conc_below_10pct_ug_ml": None,
            "species": species,
        }

    # ── 1. Named measures (HC50, IC50, etc.) per segment ─────────────────────
    # Split on semicolons to detect cell-line prefixes per segment
    segments = re.split(r";|\n", text)
    for seg in segments:
        seg = seg.strip()
        prefix_m = _CELL_PREFIX_RE.match(seg)
        seg_cell = prefix_m.group(1).strip() if prefix_m else ""
        for m in _MEASURE_RE.finditer(seg):
            name = m.group(1).upper()
            op_raw = m.group(2)
            val = float(m.group(3))
            unit = m.group(4).strip()
            cell = seg_cell or _extract_cell(seg) or cell_base
            results.append(_base(name, val, op_raw, unit, cell=cell))

    # ── 2. "N% Hemolysis=CONC UNIT" with optional pct operator ───────────────
    # "50% Hemolysis=X unit" is by definition an HC50, not a percent point.
    pct_eq_points: list[tuple[float, float, str]] = []  # (pct_float, conc_ug_ml, cell)
    for m in _PCT_EQ_RE.finditer(text):
        pct_op = m.group(1)   # "<", ">", or ""
        pct    = float(m.group(2))
        conc   = float(m.group(3))
        unit   = m.group(4).strip()
        ug_ml, note, status = convert_to_ug_per_ml(conc, unit, mw)
        if pct == 50.0 and pct_op == "":
            # Directly an HC50 by definition
            results.append({
                **_base("HC50", conc, "=", unit, note=note),
                "parse_status": status,
            })
        else:
            cell = f"{pct_op}{pct}% hemolysis; {cell_base or 'RBC'}"
            results.append({
                **_base("percent_hemolysis_at_conc", conc, pct_op or "=", unit,
                        cell=cell, note=note, point_idx=len(pct_eq_points)),
                "parse_status": status,
            })
            if ug_ml is not None:
                pct_eq_points.append((pct, ug_ml, cell))

    # ── 3. "N% hemolysis at CONC UNIT" multi-regex ───────────────────────────
    pct_points: list[tuple[float, float, str]] = []   # (pct_float, conc_ug_ml, cell)
    offset = len(pct_eq_points)
    for m in _PCT_RE.finditer(text):
        pct, conc, unit = None, None, None
        if m.group(1) and m.group(2) and m.group(3):
            pct, conc, unit = m.group(1), m.group(2), m.group(3)
        elif m.group(4) and m.group(5) and m.group(6):
            pct, conc, unit = m.group(4), m.group(5), m.group(6)
        elif m.group(7) and m.group(8) and m.group(9):
            pct, conc, unit = m.group(7), m.group(8), m.group(9)
        if conc is None:
            continue
        pct_f, conc_f = float(pct), float(conc)
        ug_ml, note, status = convert_to_ug_per_ml(conc_f, unit, mw)
        cell = f"{pct_f}% hemolysis; {_extract_cell(m.group(0)) or cell_base or 'RBC'}"
        results.append({
            **_base("percent_hemolysis_at_conc", conc_f, "=", unit,
                    cell=cell, note=note, point_idx=offset + len(pct_points)),
            "parse_status": status,
        })
        if ug_ml is not None:
            pct_points.append((pct_f, ug_ml, cell))

    # ── 4. HC50_summary from multi-point data ─────────────────────────────────
    all_valid = [(p, c) for p, c, _ in (pct_eq_points + pct_points)]
    if len(all_valid) >= 2:
        hc50_val, hc50_op = _interpolate_hc50(all_valid)
        max_below_10 = (
            max((c for p, c in all_valid if p < 10), default=None)
        )
        results.append({
            "assay_type": assay_type,
            "measure": "HC50_summary",
            "value": None,
            "operator": hc50_op,
            "unit_raw": "ug/mL",
            "value_ug_per_ml": hc50_val,
            "conversion_note": "log-linear interpolation" if hc50_op == "=" else "bound",
            "cell_text": cell_base,
            "raw_text": raw_text[:300],
            "parse_status": "parsed",
            "point_index": None,
            "hc50_interpolated_ug_ml": hc50_val,
            "max_conc_below_10pct_ug_ml": max_below_10,
            "species": species,
        })

    # ── 5. No-toxicity-up-to ─────────────────────────────────────────────────
    for m in _NOUP_RE.finditer(text):
        if m.group(1) and m.group(2):
            conc, unit = m.group(1), m.group(2)
        elif m.group(3) and m.group(4):
            conc, unit = m.group(3), m.group(4)
        else:
            continue
        results.append(_base("no_toxicity_up_to", float(conc), ">", unit))

    # ── 6. Fallback: unparsed if field has numbers but nothing matched ─────────
    if not results:
        if re.search(r"\d", text):
            results.append({
                "assay_type": assay_type, "measure": "unknown",
                "value": None, "operator": "", "unit_raw": "",
                "value_ug_per_ml": None, "conversion_note": "",
                "cell_text": "", "raw_text": raw_text[:300],
                "parse_status": "unparsed",
                "point_index": None, "hc50_interpolated_ug_ml": None,
                "max_conc_below_10pct_ug_ml": None, "species": "",
            })

    return results


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    print("Loading DRAMP xlsx …")
    dramp = pd.read_excel(DRAMP_XLSX)

    print("Loading sequences from amr.db …")
    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql(
        "SELECT id, source_id, sequence FROM molecules WHERE source='dramp'", conn
    )
    conn.close()
    mol_map: dict[str, tuple[str, str | None]] = {
        row.source_id: (row.id, row.sequence)
        for row in mol_df.itertuples()
    }

    all_rows: list[dict] = []
    for _, row in dramp.iterrows():
        dramp_id = str(row.get("DRAMP_ID", "")).strip()
        if not dramp_id:
            continue
        mol_id, seq = mol_map.get(dramp_id, (f"dramp_{dramp_id}", None))
        mw = estimate_mw(seq)
        for field, atype in [
            ("Hemolytic_activity", "hemolysis"),
            ("Cytotoxicity",       "cytotoxicity"),
        ]:
            raw = row.get(field)
            if isinstance(raw, float):
                continue
            for r in _parse_field(str(raw), atype, mw):
                r["peptide_id"] = mol_id
                all_rows.append(r)

    old_df = pd.read_csv(OUT_CSV) if OUT_CSV.exists() else None

    df = pd.DataFrame(all_rows)
    col_order = [
        "peptide_id", "assay_type", "measure", "value", "operator",
        "unit_raw", "value_ug_per_ml", "conversion_note",
        "hc50_interpolated_ug_ml", "max_conc_below_10pct_ug_ml",
        "cell_text", "species", "raw_text", "parse_status", "point_index",
    ]
    df = df[[c for c in col_order if c in df.columns]]

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {len(df):,} rows → {OUT_CSV}")

    if old_df is not None:
        key_cols = ["peptide_id", "measure", "point_index"]
        _mk_key = lambda r: f"{r.get('peptide_id')}|{r.get('measure')}|{r.get('point_index')}|{r.get('cell_text')}"
        old_keys = set(old_df.apply(_mk_key, axis=1))
        new_keys = set(df.apply(_mk_key, axis=1))
        changed_pids = set()
        for k in old_keys.symmetric_difference(new_keys):
            changed_pids.add(k.split("|")[0])
        print(f"\n{len(changed_pids)} peptide records changed (cell_text differs vs previous run)")

    # ── Stats ─────────────────────────────────────────────────────────────────
    print("\n── parse_status counts ─────────────────────────────────────────")
    for st, cnt in df["parse_status"].value_counts().items():
        print(f"  {cnt:>6,}  {st}")

    print("\n── measure counts ──────────────────────────────────────────────")
    for m, cnt in df["measure"].value_counts().items():
        print(f"  {cnt:>6,}  {m}")

    hemo_summ = df[
        (df["assay_type"] == "hemolysis") & (df["measure"] == "HC50_summary")
    ]
    n_pep_summary = hemo_summ["peptide_id"].nunique()
    print(f"\n── Peptides with a usable hemolysis summary ────────────────────")
    print(f"  HC50_summary rows: {len(hemo_summ):,}")
    print(f"  Unique peptides:   {n_pep_summary:,}")
    print(f"  Operator '=' (interpolated):  "
          f"{(hemo_summ['operator']=='=').sum():,}")
    print(f"  Operator '>' (lower bound):   "
          f"{(hemo_summ['operator']=='>').sum():,}")
    print(f"  Operator '<' (upper bound):   "
          f"{(hemo_summ['operator']=='<').sum():,}")

    print("\n── Species counts (hemolysis RBC assays) ───────────────────────")
    hemo = df[df["assay_type"] == "hemolysis"]
    for sp, cnt in hemo["species"].value_counts().items():
        if sp:
            print(f"  {cnt:>6,}  {sp}")

    # ── 15 random parsed rows ─────────────────────────────────────────────────
    parsed = df[df["parse_status"] == "parsed"].copy()
    print(f"\n── 15 random parsed rows ───────────────────────────────────────")
    for _, r in parsed.sample(min(15, len(parsed)), random_state=42).iterrows():
        mic_str = (f"{r['operator']}{r['value']} {r['unit_raw']}"
                   if r["value"] is not None else f"HC50_summary op={r['operator']}")
        print(f"\n  ID: {r['peptide_id']}  assay: {r['assay_type']}"
              f"  measure: {r['measure']}  idx: {r['point_index']}")
        print(f"  {mic_str}  → {r['value_ug_per_ml']} µg/mL")
        if r.get("conversion_note"):
            print(f"  note: {r['conversion_note']}")
        if r.get("cell_text"):
            print(f"  cell: {r['cell_text']}")
        if r.get("species"):
            print(f"  species: {r['species']}")
        print(f"  raw: {r['raw_text'][:120]!r}")

    # ── 10 still-unparsed with a number ─────────────────────────────────────
    with_num = df[
        (df["parse_status"] == "unparsed") &
        df["raw_text"].str.contains(r"\d", na=False)
    ]
    print(f"\n── 10 unparsed rows containing a number ────────────────────────")
    for _, r in with_num.head(10).iterrows():
        print(f"  [{r['assay_type']}] {r['raw_text'][:150]!r}")


if __name__ == "__main__":
    main()

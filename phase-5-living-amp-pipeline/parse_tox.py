#!/usr/bin/env python3
"""
Parse DRAMP Hemolytic_activity and Cytotoxicity fields into tidy toxicity rows.

assay_type:
  hemolysis   — from Hemolytic_activity column
  cytotoxicity — from Cytotoxicity column

measure types:
  HC50                    — hemolytic concentration, 50 % lysis
  HD50                    — hemolytic dose, 50 % lysis
  MHC                     — minimum hemolytic concentration
  EC50                    — effective concentration, 50 % (hemolysis context)
  IC50                    — inhibitory concentration, 50 % (cytotoxicity)
  LC50                    — lethal concentration, 50 %
  LD50                    — lethal dose, 50 %
  percent_hemolysis_at_conc — X % lysis at stated concentration; value = conc.
  no_toxicity_up_to        — no lysis/cytotox up to stated conc.; operator ">"

Output: data/peptide_tox.csv
Run:    python parse_tox.py
"""
from __future__ import annotations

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
    if lo in ("ug/ml", "ug/ml"):     return "ug/mL"
    if lo == "mg/l":                  return "mg/L"
    if lo in ("mg/ml", "mg/ml"):     return "mg/mL"
    if lo in ("um", "umol/l"):        return "uM"
    if lo == "nm":                    return "nM"
    if lo == "mm":                    return "mM"
    return u


def convert_to_ug_per_ml(
    value: float, unit_raw: str, mw: float | None
) -> tuple[float | None, str, str]:
    """Return (ug_per_ml, conversion_note, parse_status)."""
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

# HC50, HD50, MHC, EC50, IC50, LC50, LD50 with optional operator and value
_MEASURE_RE = re.compile(
    r"\b(HC50|HD50|MHC|EC50|IC50|LC50|LD50|MBC50)\s*"
    r"([=<>≤≥]?)\s*"
    r"(\d[\d\.]*)\s*"
    r"(" + _U + r")",
    re.IGNORECASE,
)

# Percent hemolysis AT a concentration:
#   "12% hemolysis at 250 µg/mL"
#   "hemolysis of 12% at ... 250 µg/mL"
#   "46.80% hemolysis at 2µM"
_PCT_RE = re.compile(
    r"(\d[\d\.]*)\s*%\s*(?:hemolysis|lysis|RBC\s*lysis)"
    r"(?:[^.]{0,80}?)"
    r"(?:at|at\s+concentration|concentration\s+of)\s+(?:a\s+concentration\s+of\s+)?"
    r"(\d[\d\.]*)\s*(" + _U + r")"
    r"|(?:hemolysis|lysis)\s+of\s+(\d[\d\.]*)\s*%"
    r"(?:[^.]{0,80}?)"
    r"(?:at|concentration\s+of)\s+(?:a\s+concentration\s+of\s+)?(\d[\d\.]*)\s*(" + _U + r")"
    r"|(?:induced?|causes?|showed?)\s+(?:a\s+)?(\d[\d\.]*)\s*%\s*(?:hemolysis|lysis)"
    r"(?:[^.]{0,80}?)(?:at|concentration)\s+(?:a\s+concentration\s+of\s+)?(\d[\d\.]*)\s*(" + _U + r")"
    r"|(?:Crotalicidin|peptide|compound)\s+reached\s+(\d[\d\.]*)\s*%\s*(?:hemolysis|lysis)"
    r"\s+at\s+(\d[\d\.]*)\s*(" + _U + r")",
    re.IGNORECASE | re.DOTALL,
)

# No toxicity / no hemolysis up to a stated concentration
_NOUP_RE = re.compile(
    r"(?:no\s+(?:hemolytic\s+activity|hemolysis|hemolytic|lysis|cytotoxic(?:ity)?)"
    r"|not\s+(?:hemolytic|cytotoxic|lytic|toxic)\s+to\b"
    r"|not\s+cytotoxic\b"
    r"|was\s+not\s+(?:hemolytic|cytotoxic)"
    r"|non[- ]hemolytic)"
    r"[^.]{0,160}?"
    r"(\d[\d\.]*)\s*(" + _U + r")"
    r"|up\s+to\s+(\d[\d\.]*)\s*(" + _U + r")[^.]{0,80}?"
    r"(?:was\s+)?not\s+(?:hemolytic|cytotoxic|lytic|toxic)",
    re.IGNORECASE | re.DOTALL,
)

# Cell type context
_CELL_RE = re.compile(
    r"(?:against|on|in|from|of)\s+"
    r"(?:(?:human|rat|rabbit|sheep|horse|bovine|murine|mouse|monkey|porcine|equine)\s+)?"
    r"(?:red\s+blood\s+cells?|erythrocytes?|RBC[s]?|blood\s+cells?)"
    r"|(?:against|in)\s+"
    r"(HeLa|Vero|HEK[2-9]\d*|P388|Jurkat|MCF-7|A549|PBMC|L929|J774|"
    r"RAW\s*264|Caco-2|HepG2?|A375|K562|CEM|MOLT|U937|HT-?29|SW480|"
    r"PC-?3|DU145|LNCaP|MRC-5|Hep[G-]?2?|HCT|Vero|Sp2|NS0)\b",
    re.IGNORECASE,
)

# Boilerplate to skip
_NOISE_RE = re.compile(
    r"^No\s+(?:hemolysis|hemolytic|cytotoxicity)\s+information"
    r"|^No\s+cytotoxicity\s+information\s+found"
    r"|^Not\s+included\s+yet",
    re.IGNORECASE,
)

# Operator normalisation
_OP_MAP = {"=": "=", "": "=", "<": "<", ">": ">",
           "≤": "≤", "≥": "≥"}


def _norm_op(raw: str) -> str:
    return _OP_MAP.get(raw.strip(), raw.strip() or "=")


def _extract_cell(text: str) -> str:
    m = _CELL_RE.search(text)
    if not m:
        return ""
    return m.group(0).strip()[:80]


# ── Single-field parser ───────────────────────────────────────────────────────
def _parse_field(
    raw_text: str,
    assay_type: str,
    mw: float | None,
) -> list[dict]:
    """Parse one DRAMP text field into a list of measurement dicts."""
    if not raw_text or not isinstance(raw_text, str):
        return []
    raw_text = raw_text.strip()
    if _NOISE_RE.match(raw_text):
        return []

    # Normalise "##" separators (same as Target_Organism)
    text = raw_text.replace("##", "; ")
    results: list[dict] = []

    def _row(measure, value, operator, unit_raw, cell="", status="parsed", note="") -> dict:
        ug, conv, st = convert_to_ug_per_ml(value, unit_raw, mw)
        if status == "parsed":
            status = st
        if not note:
            note = conv
        return {
            "assay_type":      assay_type,
            "measure":         measure,
            "value":           round(value, 6),
            "operator":        _norm_op(operator),
            "unit_raw":        unit_raw,
            "value_ug_per_ml": ug,
            "conversion_note": note,
            "cell_text":       cell or _extract_cell(text),
            "raw_text":        raw_text[:300],
            "parse_status":    status,
        }

    # 1. HC50/HD50/MHC/EC50/IC50/LC50/LD50
    for m in _MEASURE_RE.finditer(text):
        measure  = m.group(1).upper()
        op_raw   = m.group(2)
        value    = float(m.group(3))
        unit_raw = m.group(4).strip()
        results.append(_row(measure, value, op_raw, unit_raw))

    # 2. Percent hemolysis at concentration (value = concentration)
    for m in _PCT_RE.finditer(text):
        # Different capture groups depending on which alt matched
        pct, conc, unit = None, None, None
        if m.group(1) and m.group(2) and m.group(3):      # alt 1
            pct, conc, unit = m.group(1), m.group(2), m.group(3)
        elif m.group(4) and m.group(5) and m.group(6):    # alt 2
            pct, conc, unit = m.group(4), m.group(5), m.group(6)
        elif m.group(7) and m.group(8) and m.group(9):    # alt 3
            pct, conc, unit = m.group(7), m.group(8), m.group(9)
        elif m.group(10) and m.group(11) and m.group(12): # alt 4
            pct, conc, unit = m.group(10), m.group(11), m.group(12)
        if conc is None:
            continue
        cell = f"{pct}% hemolysis; " + (_extract_cell(text) or "RBC")
        results.append(_row("percent_hemolysis_at_conc", float(conc), "=", unit, cell=cell))

    # 3. No toxicity up to concentration (operator ">" — actual threshold above this)
    for m in _NOUP_RE.finditer(text):
        if m.group(1) and m.group(2):
            conc, unit = m.group(1), m.group(2)
        elif m.group(3) and m.group(4):
            conc, unit = m.group(3), m.group(4)
        else:
            continue
        results.append(_row("no_toxicity_up_to", float(conc), ">", unit))

    if not results:
        # Field had content but we couldn't parse any measurement
        if re.search(r'\d', text):
            results.append({
                "assay_type":      assay_type,
                "measure":         "unknown",
                "value":           None,
                "operator":        "",
                "unit_raw":        "",
                "value_ug_per_ml": None,
                "conversion_note": "",
                "cell_text":       "",
                "raw_text":        raw_text[:300],
                "parse_status":    "unparsed",
            })

    return results


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    import random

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
            if isinstance(raw, float):  # NaN
                continue
            for r in _parse_field(str(raw), atype, mw):
                r["peptide_id"] = mol_id
                all_rows.append(r)

    df = pd.DataFrame(all_rows)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {len(df):,} rows → {OUT_CSV}")

    # ── Stats ─────────────────────────────────────────────────────────────────
    print("\n── parse_status counts ─────────────────────────────────────────")
    for st, cnt in df["parse_status"].value_counts().items():
        print(f"  {cnt:>6,}  {st}")

    print("\n── measure counts ──────────────────────────────────────────────")
    for m, cnt in df["measure"].value_counts().items():
        print(f"  {cnt:>6,}  {m}")

    print("\n── assay_type × measure ────────────────────────────────────────")
    print(
        df.groupby(["assay_type", "measure"])
          .size()
          .reset_index(name="count")
          .to_string(index=False)
    )

    # ── 15 random parsed rows ─────────────────────────────────────────────────
    parsed = df[df["parse_status"] == "parsed"].copy()
    print(f"\n── 15 random parsed rows ───────────────────────────────────────")
    for _, r in parsed.sample(min(15, len(parsed)), random_state=42).iterrows():
        print(f"\n  ID: {r['peptide_id']}  assay: {r['assay_type']}  measure: {r['measure']}")
        print(f"  {r['operator']}{r['value']} {r['unit_raw']}  → {r['value_ug_per_ml']} µg/mL")
        if r["conversion_note"]:
            print(f"  note: {r['conversion_note']}")
        if r["cell_text"]:
            print(f"  cell: {r['cell_text']}")
        print(f"  raw: {r['raw_text'][:120]!r}")

    # ── 10 failed parses ─────────────────────────────────────────────────────
    unparsed = df[df["parse_status"] == "unparsed"]
    print(f"\n── 10 unparsed rows (raw_text) ─────────────────────────────────")
    for _, r in unparsed.head(10).iterrows():
        print(f"  [{r['assay_type']}] {r['raw_text'][:150]!r}")


if __name__ == "__main__":
    main()

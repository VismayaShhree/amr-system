#!/usr/bin/env python3
"""
Parse DRAMP Target_Organism free text into a tidy MIC table.

Output: data/peptide_mic.csv
Columns:
    peptide_id, source, organism_text, organism_species,
    mic_value, mic_low, mic_high, mic_unit_raw, mic_operator,
    mic_ug_per_ml, conversion_note, strain_note, parse_status

Run:
    python parse_mic.py
"""
from __future__ import annotations

import math
import re
import sqlite3
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DB = HERE / "../phase-1-intelligence-layer/data/amr.db"
DRAMP_XLSX = HERE / "../phase-1-intelligence-layer/data/cache/dramp/dramp_general.xlsx"
OUT_CSV = HERE / "data/peptide_mic.csv"

# ── amino-acid average residue masses (Da) ──────────────────────────────────
_AA_MASS: dict[str, float] = {
    "A":  71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886,
    "C": 103.1388, "E": 129.1155, "Q": 128.1307, "G":  57.0519,
    "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741,
    "M": 131.1926, "F": 147.1766, "P":  97.1167, "S":  87.0782,
    "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V":  99.1326,
}


def estimate_mw(seq: str | None) -> float | None:
    """Average MW from sequence: sum of residue masses + 18.015 (water)."""
    if not seq:
        return None
    mass = sum(_AA_MASS.get(c, 111.1) for c in seq.upper() if c.isalpha())
    return round(mass + 18.015, 2) if mass > 0 else None


# ── unit normalisation ───────────────────────────────────────────────────────
def _norm_unit(raw: str) -> str:
    u = raw.strip()
    # unify unicode letters
    u = u.replace("µ", "u").replace("μ", "u").replace("Â", "").replace("–", "-")
    # strip trailing condition like "(low-salt)"
    u = re.sub(r"\(.*", "", u).strip()
    # strip trailing MBC or similar annotations
    u = re.sub(r";.*", "", u).strip()
    lo = u.lower()
    if lo in ("ug/ml", "ug/ml", "ug/ml"):  return "ug/mL"
    if lo == "ug/ml":                        return "ug/mL"
    if lo == "mg/l":                         return "mg/L"
    if lo in ("mg/ml", "mg/ml"):             return "mg/mL"
    if lo in ("ng/ml", "ng/ml"):             return "ng/mL"
    if lo in ("um", "microm", "umol/l"):     return "uM"
    if lo == "nm":                           return "nM"
    if lo == "mm":                           return "mM"
    if lo in ("pmol/ml", "pmol/ml"):        return "pmol/mL"
    if lo in ("mug/ml", "mug/ml"):          return "ug/mL"   # typo for µg/ml
    return u


def convert_to_ug_per_ml(
    value: float, unit_raw: str, mw: float | None
) -> tuple[float | None, str, str]:
    """Return (ug_per_ml, conversion_note, parse_status)."""
    unit = _norm_unit(unit_raw)
    lo = unit.lower().replace("µ", "u").replace("μ", "u")

    # Direct mass/volume conversions
    if lo in ("ug/ml", "ug/ml"):
        return round(value, 6), "", "parsed"
    if lo == "mg/l":                       # mg/L == µg/mL exactly
        return round(value, 6), "", "parsed"
    if lo == "mg/ml":
        return round(value * 1000.0, 6), "", "parsed"
    if lo == "ng/ml":
        return round(value / 1000.0, 6), "", "parsed"

    # Molar conversions – need MW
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
    if lo == "pmol/ml":                    # pmol/mL == nM
        if mw is None:
            return None, "no sequence for MW", "no_sequence"
        return round(value * mw / 1_000_000.0, 6), "MW estimated from sequence", "parsed"

    return None, f"unit not convertible: {unit_raw}", "unit_not_convertible"


# ── MIC pattern ──────────────────────────────────────────────────────────────
# Matches:  MIC [operator] value [- value2] unit
_UNIT_ALT = (
    r"(?:m?[uµμ]g/m[Ll]"           # µg/ml, mg/ml, ug/ml, mug/ml
    r"|mg/[Ll]"                      # mg/L
    r"|ng/m[Ll]"                     # ng/ml
    r"|[µμu]mol/L|umol/L"            # µmol/L
    r"|[µμu]M(?:\([^)]*\))?"        # µM, possibly µM(low-salt)
    r"|microM"
    r"|nM"
    r"|mM"
    r"|pmol/m[Ll]"                   # pmol/ml
    r"|AU/[µμu]g|AU/ml)"             # unconvertible activity units
)

_MIC_RE = re.compile(
    r"\bMIC\s*"
    r"([=:≤≥<>≦≧]{0,2})\s*"          # operator (may be empty → exact)
    r"(\d+\.?\d*)"                    # first numeric value
    r"(?:\s*[-–]\s*(\d+\.?\d*))?"    # optional range second value
    r"\s*"
    r"(" + _UNIT_ALT + r")",
    re.IGNORECASE,
)

# ── operator normalisation ────────────────────────────────────────────────────
_OP_MAP = {"=": "=", ":": "=", "": "=",
           "<": "<", ">": ">", "≤": "≤", "≥": "≥",
           "≦": "≤", "≧": "≥"}


def _norm_op(raw: str) -> str:
    raw = raw.strip()
    return _OP_MAP.get(raw, raw or "=")


# ── strain note extraction ────────────────────────────────────────────────────
_STRAIN_RE = re.compile(
    r"("
    r"MRSA|MSSA|VISA|VRSA|MDR|XDR|PDR"
    r"|carbapenem[- ]resistant"
    r"|methicillin[- ]resistant"
    r"|vancomycin[- ]intermediate"
    r"|vancomycin[- ]resistant"
    r"|clinical\s+isolate"
    r"|resistant"
    r"|susceptible"
    r"|ATCC\s*[\w\d]+"
    r"|ATCC[\w\d]+"
    r"|NCDO\s*\d+"
    r"|JCM\s*\d+"
    r"|NCTC\s*\d+"
    r"|CCARM\s*[\w\d]+"
    r"|strain[:\s]+[\w\d]+"
    r"|L\d{2,4}"                    # lab codes like L100, L819
    r")",
    re.IGNORECASE,
)


def extract_strain_note(text: str) -> str:
    parts = [m.group(0).strip() for m in _STRAIN_RE.finditer(text)]
    return "; ".join(dict.fromkeys(parts)) if parts else ""


# ── organism name normalisation ───────────────────────────────────────────────
_LEADING_CODE_RE = re.compile(r"^[A-Z]\d{2,4}\s+")       # L100, L819 etc.
_ATCC_RE = re.compile(r"\s+(?:ATCC|JCM|NCDO|NCTC)\s*[\w\d]+", re.I)
_STRAIN_LABEL_RE = re.compile(r"\s+strain\s+[\w\d]+", re.I)
_CONDITION_TAG_RE = re.compile(r"\[.*?\]")                # [No NaCl] etc.

# Common single-letter abbreviations → full genus
_GENUS_EXPAND = {
    "E.":  "Escherichia",
    "S.":  "Staphylococcus",   # most common S. in bacteriology context
    "K.":  "Klebsiella",
    "P.":  "Pseudomonas",
    "A.":  "Acinetobacter",
    "N.":  "Neisseria",
    "L.":  "Lactobacillus",
    "B.":  "Bacillus",
    "C.":  "Clostridium",
    "M.":  "Micrococcus",
    "H.":  "Haemophilus",
    "R.":  "Ruminococcus",
    "W.":  "Weissella",
    "V.":  "Vibrio",
}


def normalize_organism(text: str) -> str:
    t = _CONDITION_TAG_RE.sub("", text).strip()
    t = _LEADING_CODE_RE.sub("", t).strip()
    t = _ATCC_RE.sub("", t).strip()
    t = _STRAIN_LABEL_RE.sub("", t).strip()
    # strip trailing identifiers (number-only tokens)
    words = t.split()
    clean: list[str] = []
    for w in words:
        # stop at purely numeric / code tokens after genus+species grabbed
        if len(clean) >= 2 and re.match(r"^[\d\w]{4,}$", w) and not w[0].isupper():
            break
        clean.append(w)
    t = " ".join(clean).strip(" .,;")
    # expand single-letter abbreviation
    parts = t.split(None, 1)
    if parts and re.match(r"^[A-Z]\.$", parts[0]):
        expanded = _GENUS_EXPAND.get(parts[0])
        if expanded:
            t = expanded + (" " + parts[1] if len(parts) > 1 else "")
    return t.strip()


# ── top-level segment splitter ────────────────────────────────────────────────
def _split_top_level(text: str) -> list[str]:
    """Split on commas/semicolons not inside parentheses."""
    segments: list[str] = []
    depth = 0
    buf: list[str] = []
    for ch in text:
        if ch == "(":
            depth += 1
            buf.append(ch)
        elif ch == ")":
            depth -= 1
            buf.append(ch)
        elif ch in (",", ";") and depth == 0:
            s = "".join(buf).strip()
            if s:
                segments.append(s)
            buf = []
        else:
            buf.append(ch)
    s = "".join(buf).strip()
    if s:
        segments.append(s)
    return segments


# ── preamble stripper ─────────────────────────────────────────────────────────
_PREAMBLE_RE = re.compile(
    r"^\s*(?:"
    r"\[Ref\.[^\]]*\]"                           # [Ref.12345]
    r"|\[[^\]]*\]"                               # [condition]
    r")\s*",
    re.IGNORECASE,
)
_SECTION_HEADER_RE = re.compile(
    r"^(?:"
    r"Gram-(?:positive|negative)\s+bacter(?:ium|ia)"
    r"|Human\s+pathogen(?:s)?"
    r"|Fungi|Virus(?:es)?|Archaea|Tumor\s+cells?"
    r"|Gram-[a-z]+\s+[a-z]+"
    r"|PD|RD|PI|FA|Note|NOTE"
    r")\s*:\s*",
    re.IGNORECASE,
)


def _strip_preamble(text: str) -> str:
    text = _PREAMBLE_RE.sub("", text).strip()
    text = _SECTION_HEADER_RE.sub("", text, count=1).strip()
    return text


# ── main parser ───────────────────────────────────────────────────────────────
def parse_target_organism(
    peptide_id: str, source: str, seq: str | None, raw_to: str
) -> list[dict]:
    """Parse one DRAMP Target_Organism string into MIC rows."""
    if not raw_to or not isinstance(raw_to, str):
        return []

    mw = estimate_mw(seq)
    results: list[dict] = []
    seen: set[str] = set()    # (peptide_id, organism_text) dedup key

    # 1. Replace ## section delimiter with a real separator
    text = raw_to.replace("##", ";")

    # 2. Split into sections on ;
    sections = text.split(";")

    for section in sections:
        section = _strip_preamble(section).strip()
        if not section:
            continue

        # 3. Top-level comma split → individual organism entries
        segments = _split_top_level(section)

        for seg in segments:
            seg = seg.strip(" .,")
            if not seg:
                continue

            # Check if this segment has a MIC pattern at all
            if not re.search(r"\bMIC\b", seg, re.I):
                continue

            # 4. Find the (MIC...) position
            mic_paren = re.search(r"\(MIC", seg, re.I)
            if mic_paren:
                org_text = seg[: mic_paren.start()].strip(" .,")
                mic_content = seg[mic_paren.start():]
            else:
                # MIC not in parens – try to find it directly
                mic_direct = _MIC_RE.search(seg)
                if not mic_direct:
                    results.append(_unparsed_row(peptide_id, source, seg))
                    continue
                org_text = seg[: mic_direct.start()].strip(" .,")
                mic_content = seg[mic_direct.start():]

            # 5. Parse the MIC value from mic_content
            mic_match = _MIC_RE.search(mic_content)
            if not mic_match:
                # We saw "MIC" but couldn't parse it
                results.append(_unparsed_row(peptide_id, source, seg, org_text))
                continue

            op_raw = mic_match.group(1).strip()
            val1 = float(mic_match.group(2))
            val2_str = mic_match.group(3)
            unit_raw = mic_match.group(4).strip()

            if val2_str:
                val2 = float(val2_str)
                mic_low = min(val1, val2)
                mic_high = max(val1, val2)
                # geometric mean for ranking
                mic_value = math.sqrt(mic_low * mic_high)
                conv_note_extra = "geometric mean of range; "
                is_range = True
            else:
                mic_low = mic_high = mic_value = val1
                conv_note_extra = ""
                is_range = False

            operator = _norm_op(op_raw)
            ug_per_ml, conv_note, status = convert_to_ug_per_ml(mic_value, unit_raw, mw)
            if conv_note_extra:
                conv_note = conv_note_extra + conv_note

            org_clean = normalize_organism(org_text)
            strain = extract_strain_note(org_text)

            # Dedup: one row per (peptide_id, org_clean) — keep first occurrence
            key = (peptide_id, org_clean.lower()[:60])
            if key in seen:
                continue
            seen.add(key)

            results.append({
                "peptide_id":      peptide_id,
                "source":          source,
                "organism_text":   org_text,
                "organism_species": org_clean,
                "mic_value":       None if is_range else round(val1, 6),
                "mic_low":         round(mic_low, 6) if is_range else None,
                "mic_high":        round(mic_high, 6) if is_range else None,
                "mic_unit_raw":    unit_raw,
                "mic_operator":    operator,
                "mic_ug_per_ml":   ug_per_ml,
                "conversion_note": conv_note,
                "strain_note":     strain,
                "parse_status":    status,
            })

    return results


def _unparsed_row(
    peptide_id: str, source: str, raw_seg: str, org_text: str = ""
) -> dict:
    return {
        "peptide_id":      peptide_id,
        "source":          source,
        "organism_text":   org_text or raw_seg[:120],
        "organism_species": "",
        "mic_value":       None,
        "mic_low":         None,
        "mic_high":        None,
        "mic_unit_raw":    "",
        "mic_operator":    "",
        "mic_ug_per_ml":   None,
        "conversion_note": "",
        "strain_note":     "",
        "parse_status":    "unparsed",
    }


# ── pathogen coverage from parsed table ──────────────────────────────────────
_PATHOGEN_KEYWORDS: dict[str, list[str]] = {
    "Acinetobacter baumannii":  ["acinetobacter baumannii", "a. baumannii", "a.baumannii"],
    "Neisseria gonorrhoeae":    ["neisseria gonorrhoeae", "n. gonorrhoeae", "n.gonorrhoeae"],
    "Escherichia coli":         ["escherichia coli", "e. coli", "e.coli"],
    "Salmonella":               ["salmonella"],
    "Klebsiella pneumoniae":    ["klebsiella pneumoniae", "k. pneumoniae", "k.pneumoniae"],
}


def pathogen_mic_counts(mic_df: pd.DataFrame) -> dict[str, int]:
    """Count distinct peptide_ids with a parsed MIC for each priority pathogen."""
    parsed = mic_df[mic_df["parse_status"].isin(["parsed"])]
    counts: dict[str, int] = {}
    for pathogen, kws in _PATHOGEN_KEYWORDS.items():
        org_lo = parsed["organism_text"].str.lower().fillna("")
        mask = pd.Series([False] * len(parsed), index=parsed.index)
        for kw in kws:
            mask |= org_lo.str.contains(re.escape(kw), regex=True)
        counts[pathogen] = parsed.loc[mask, "peptide_id"].nunique()
    return counts


# ── main ─────────────────────────────────────────────────────────────────────
def main() -> None:
    import random

    print("Loading DRAMP xlsx …")
    dramp = pd.read_excel(DRAMP_XLSX)

    print("Loading molecules from amr.db …")
    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql(
        "SELECT id, source_id, sequence FROM molecules WHERE source='dramp'", conn
    )
    conn.close()

    # Build lookup: dramp_id → (molecule_id, sequence)
    mol_map: dict[str, tuple[str, str | None]] = {
        row.source_id: (row.id, row.sequence)
        for row in mol_df.itertuples()
    }

    print(f"Parsing {len(dramp):,} DRAMP rows …")
    all_rows: list[dict] = []
    raw_map: dict[str, str] = {}  # peptide_id → raw Target_Organism

    for _, row in dramp.iterrows():
        dramp_id = str(row.get("DRAMP_ID", "")).strip()
        if not dramp_id:
            continue
        to_raw = row.get("Target_Organism")
        if not isinstance(to_raw, str) or not to_raw.strip():
            continue
        mol_id, seq = mol_map.get(dramp_id, (f"dramp_{dramp_id}", None))
        raw_map[mol_id] = to_raw
        parsed = parse_target_organism(mol_id, "dramp", seq, to_raw)
        all_rows.extend(parsed)

    mic_df = pd.DataFrame(all_rows)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    mic_df.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {len(mic_df):,} rows → {OUT_CSV}")

    # ── stats ─────────────────────────────────────────────────────────────
    total = len(mic_df)
    parsed_n = (mic_df["parse_status"] == "parsed").sum()
    unparsed_n = (mic_df["parse_status"] == "unparsed").sum()
    noconv_n = (mic_df["parse_status"] == "unit_not_convertible").sum()
    noseq_n = (mic_df["parse_status"] == "no_sequence").sum()

    print(f"\n── Parse stats ──────────────────────────────")
    print(f"  Total rows:             {total:>8,}")
    print(f"  parsed:                 {parsed_n:>8,}")
    print(f"  unparsed:               {unparsed_n:>8,}")
    print(f"  unit_not_convertible:   {noconv_n:>8,}")
    print(f"  no_sequence:            {noseq_n:>8,}")

    print(f"\n── Unit counts (mic_unit_raw) ────────────────")
    unit_counts = mic_df["mic_unit_raw"].value_counts().head(20)
    for u, c in unit_counts.items():
        print(f"  {c:>6,}  {u!r}")

    print(f"\n── Operator counts ──────────────────────────")
    op_counts = mic_df["mic_operator"].value_counts()
    for op, c in op_counts.items():
        print(f"  {c:>6,}  {op!r}")

    print(f"\n── Top 25 unparsed segment text patterns ────")
    unparsed_texts = mic_df.loc[mic_df["parse_status"] == "unparsed", "organism_text"]
    # Show most common beginnings (first 60 chars)
    pattern_counts = Counter(t[:60].strip() for t in unparsed_texts)
    for pat, c in pattern_counts.most_common(25):
        print(f"  {c:>4,}  {pat!r}")

    # ── 20 random parsed rows ─────────────────────────────────────────────
    print(f"\n── 20 random parsed rows with raw text ─────")
    parsed_df = mic_df[mic_df["parse_status"] == "parsed"].copy()
    molar_df = parsed_df[parsed_df["conversion_note"].str.contains("MW estimated", na=False)]
    range_df = parsed_df[parsed_df["mic_low"].notna()]
    strain_df = parsed_df[parsed_df["strain_note"].str.len() > 0]

    sample_ids = set()
    showcase: list[pd.Series] = []

    def _add_sample(pool: pd.DataFrame, n: int) -> None:
        available = pool[~pool.index.isin(sample_ids)]
        for _, r in available.sample(min(n, len(available)),
                                      random_state=42).iterrows():
            if len(showcase) < 20 and r.name not in sample_ids:
                showcase.append(r)
                sample_ids.add(r.name)

    _add_sample(molar_df, 5)
    _add_sample(range_df, 3)
    _add_sample(strain_df, 3)
    remaining = parsed_df[~parsed_df.index.isin(sample_ids)]
    _add_sample(remaining, 20 - len(showcase))

    random.seed(42)
    for r in showcase:
        raw = raw_map.get(r["peptide_id"], "")[:120]
        print(f"\n  ID:         {r['peptide_id']}")
        print(f"  org_text:   {r['organism_text']!r}")
        print(f"  species:    {r['organism_species']!r}")
        mic_display = r['mic_value'] if r['mic_value'] is not None else f"{r['mic_low']}-{r['mic_high']}"
        print(f"  MIC:        {r['mic_operator']}{mic_display} {r['mic_unit_raw']}")
        print(f"  ug/mL:      {r['mic_ug_per_ml']}")
        print(f"  note:       {r['conversion_note'] or '-'}")
        print(f"  strain:     {r['strain_note'] or '-'}")
        print(f"  status:     {r['parse_status']}")
        print(f"  raw(120):   {raw!r}")

    # ── per-pathogen comparison ───────────────────────────────────────────
    print(f"\n── Per-pathogen MIC coverage comparison ─────")
    print(f"  {'Pathogen':<30}  {'old with_MIC':>12}  {'new exact-org':>13}  {'Δ':>6}")

    old_counts = {
        "Acinetobacter baumannii":  107,   # from data/peptide_coverage.csv species_with_mic
        "Neisseria gonorrhoeae":      4,
        "Escherichia coli":        1877,
        "Salmonella":               443,
        "Klebsiella pneumoniae":    254,
    }
    new_counts = pathogen_mic_counts(mic_df)
    for pathogen in old_counts:
        old = old_counts[pathogen]
        new = new_counts.get(pathogen, 0)
        print(f"  {pathogen:<30}  {old:>12,}  {new:>13,}  {new-old:>+6,}")

    print(f"""
Why they differ:
  Old method (coverage.py): a peptide is counted if its target_organisms string
  contains the pathogen keyword AND *any* MIC pattern anywhere in that string.
  If a peptide lists 20 organisms with MIC data, but only organisms 1-19 are
  E. coli and organism 20 is Salmonella with the MIC, the peptide was still
  counted for E. coli under the old method.

  New method (parse_mic.py): counts only peptides with a MIC value in a parsed
  row where organism_text specifically mentions that pathogen—i.e. the MIC was
  measured against that organism. This is more conservative and more accurate.
  Differences are also partly due to abbreviated names (e.g. "E. coli") that
  the old substring match caught but the new match may miss or catch differently.
""")


if __name__ == "__main__":
    main()

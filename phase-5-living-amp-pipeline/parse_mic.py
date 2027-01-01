#!/usr/bin/env python3
"""
Parse DRAMP Target_Organism free text into a tidy MIC table.

Changes v2:
  - Abbreviation expansion built from DRAMP data (no fixed genus map).
    Lookup: full binomials with pair-count >= MIN_PAIR_FREQ=5 (removes 1-off
    errors like the 3 occurrences of "Streptococcus aureus" in DRAMP).
    Typo genera (edit distance <=2 of each other, same first letter + epithet)
    merged to the most-frequent spelling.
  - organism_species normalised to genus + epithet only (two words).
  - Salmonella serovars mapped to Salmonella enterica; serovar in strain_note.
  - Fuzzy matching (edit distance <=2) for 5 priority target species only.
    Every fuzzy merge written to data/fuzzy_merges.csv.

Output: data/peptide_mic.csv, data/fuzzy_merges.csv
Run:    python parse_mic.py
"""
from __future__ import annotations

import math
import re
import sqlite3
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DB = HERE / "../phase-1-intelligence-layer/data/amr.db"
DRAMP_XLSX = HERE / "../phase-1-intelligence-layer/data/cache/dramp/dramp_general.xlsx"
OUT_CSV = HERE / "data/peptide_mic.csv"
FUZZY_CSV = HERE / "data/fuzzy_merges.csv"

# ── amino-acid average residue masses (Da) ────────────────────────────────────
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


# ── edit distance ─────────────────────────────────────────────────────────────
def edit_distance(a: str, b: str) -> int:
    """Standard Levenshtein distance."""
    m, n = len(a), len(b)
    if m < n:
        a, b, m, n = b, a, n, m
    row = list(range(n + 1))
    for c in a:
        new_row = [row[0] + 1]
        for j, d in enumerate(b):
            new_row.append(min(new_row[-1] + 1, row[j + 1] + 1, row[j] + (c != d)))
        row = new_row
    return row[n]


# ── abbreviation lookup (built from DRAMP data) ───────────────────────────────
# (first_letter, epithet_lower) → frozenset of canonical genera
_ABBREV_LOOKUP: dict[tuple[str, str], frozenset[str]] = {}

# Resolution tracking: (letter, epithet) → [resolved_to | None, candidates, count]
_ABBREV_STATS: dict[tuple[str, str], list] = {}

_GENUS_SKIP = frozenset({
    "Gram", "Human", "Fungi", "Virus", "Archaea", "Yeast",
    "Note", "Ref", "The", "No", "Low", "High", "Medium",
    "Methicillin", "Vancomycin", "Carbapenem", "Drug", "Type",
    "Strain", "Standard", "Natural", "Novel", "Field",
    "Mixed", "None", "Not", "Unknown", "Other", "Several",
    "Shows", "Slime", "Soluble", "Sub", "Severe", "Synthetic",
    "Susceptibility", "Stigmurin", "Singapore",
})

_FULL_BINOMIAL_RE = re.compile(
    r"\b([A-Z][a-z]{2,})\s+([A-Za-z][a-z\-]{2,})\b"
)
MIN_PAIR_FREQ: int = 5


def _merge_typo_genera(freq_dict: dict[str, int]) -> frozenset[str]:
    """
    Merge genus spellings that are within edit distance 2 of each other.
    Representative of each cluster = most frequent spelling.
    Returns frozenset of canonical (most-frequent) genus names.
    """
    sorted_genera = sorted(freq_dict, key=lambda g: -freq_dict[g])
    groups: list[list[str]] = []
    for g in sorted_genera:
        placed = False
        for grp in groups:
            if edit_distance(g.lower(), grp[0].lower()) <= 2:
                grp.append(g)
                placed = True
                break
        if not placed:
            groups.append([g])
    return frozenset(grp[0] for grp in groups)


def build_abbreviation_lookup(
    texts: list[str], min_pair_freq: int = MIN_PAIR_FREQ
) -> dict[tuple[str, str], frozenset[str]]:
    """
    Scan all Target_Organism texts for full binomials (Genus species).
    Build (first_letter, epithet_lower) → frozenset[canonical_genus].

    Only includes genus-epithet pairs seen >= min_pair_freq times
    (to filter one-off data-entry errors like "Streptococcus aureus").
    Typo variants of the same genus are merged to the most-frequent spelling.
    """
    pair_counts: dict[tuple[str, str, str], int] = Counter()
    for t in texts:
        if not isinstance(t, str):
            continue
        for m in _FULL_BINOMIAL_RE.finditer(t):
            g = m.group(1)
            if g in _GENUS_SKIP or len(g) < 3:
                continue
            e = m.group(2).lower()
            pair_counts[(g[0], e, g)] += 1

    # Group by (letter, epithet) and filter
    by_key: dict[tuple[str, str], dict[str, int]] = defaultdict(dict)
    for (l, e, g), cnt in pair_counts.items():
        if cnt >= min_pair_freq:
            by_key[(l, e)][g] = cnt

    return {k: _merge_typo_genera(fd) for k, fd in by_key.items()}


def set_abbreviation_lookup(
    lookup: dict[tuple[str, str], frozenset[str]]
) -> None:
    """Inject a custom lookup (for testing)."""
    global _ABBREV_LOOKUP, _ABBREV_STATS
    _ABBREV_LOOKUP = lookup
    _ABBREV_STATS = {}


def resolve_abbreviated_genus(letter: str, epithet: str) -> str | None:
    """
    Resolve 'X. epithet' using the lookup.
    Tracks resolution statistics. Returns genus if unambiguous, else None.
    """
    key = (letter, epithet.lower())
    candidates = _ABBREV_LOOKUP.get(key, frozenset())
    if key not in _ABBREV_STATS:
        _ABBREV_STATS[key] = [None, candidates, 0]
    rec = _ABBREV_STATS[key]
    rec[2] += 1
    if len(candidates) == 1:
        rec[0] = next(iter(candidates))
        return rec[0]
    rec[0] = None
    return None


def print_abbreviation_stats() -> None:
    """Print resolved and unresolved abbreviation statistics."""
    resolved = {k: v for k, v in _ABBREV_STATS.items() if v[0] is not None}
    unresolved = {k: v for k, v in _ABBREV_STATS.items() if v[0] is None}

    print("\n── Resolved abbreviations ───────────────────────────────────────")
    for (l, e), (genus, cands, cnt) in sorted(resolved.items(),
                                               key=lambda x: -x[1][2]):
        print(f"  {cnt:5,}  {l}. {e:<25} → {genus}")

    print("\n── Unresolved abbreviations (multiple or no genera) ─────────────")
    for (l, e), (_, cands, cnt) in sorted(unresolved.items(),
                                           key=lambda x: -x[1][2]):
        print(f"  {cnt:5,}  {l}. {e:<25} → {set(cands) or 'NOT FOUND'}")


# ── organism normalisation ────────────────────────────────────────────────────
_CONDITION_TAG_RE = re.compile(r"\[[^\]]*\]")
_LEADING_CODE_RE = re.compile(r"^[A-Z]\d{2,4}\s+")

_SALMONELLA_SEROVARS: frozenset[str] = frozenset({
    "typhimurium", "typhimorium",      # + common misspelling
    "enteritidis", "enteriditis",      # + common misspelling
    "typhi", "paratyphi", "choleraesuis", "dublin", "heidelberg",
    "newport", "agona", "montevideo", "infantis", "stanley", "kentucky",
    "virchow", "braenderup", "hadar", "muenchen", "mbandaka",
    "anatum", "senftenberg", "worthington", "bareilly", "indiana",
    "corvallis", "rissen", "bovismorbificans", "give", "abony",
})


def _normalize_salmonella(epithet: str, org_text: str) -> tuple[str, str]:
    """
    If epithet (or its fuzzy match, edit distance <=1) is a known Salmonella
    serovar, return ('Salmonella enterica', 'serovar X').
    If epithet is 'enterica' or 'bongori', return the species as-is.
    Otherwise return ('Salmonella <epithet>', '').
    Check org_text for explicit 'ser.'/'serovar' annotation too.
    """
    e_lo = epithet.lower()

    # Explicit serovar annotation in the full text
    sv_ann = re.search(r"(?:ser\.|serovar|sv\.)\s*([A-Z][a-z]+)", org_text, re.I)
    if sv_ann:
        return "Salmonella enterica", f"serovar {sv_ann.group(1).capitalize()}"

    # Exact serovar match
    if e_lo in _SALMONELLA_SEROVARS:
        return "Salmonella enterica", f"serovar {epithet.capitalize()}"

    # Fuzzy serovar match (edit distance <= 1)
    for sv in _SALMONELLA_SEROVARS:
        if edit_distance(e_lo, sv) <= 1:
            return "Salmonella enterica", f"serovar {sv.capitalize()} (fuzzy from {epithet})"

    if e_lo == "enterica":
        return "Salmonella enterica", ""
    if e_lo == "bongori":
        return "Salmonella bongori", ""

    return f"Salmonella {epithet}", ""


_ABBREV_RE = re.compile(r"(?:^|\s)([A-Z])\.\s+([A-Za-z][a-z\-]{2,})")
_FULL_ORG_RE = re.compile(r"\b([A-Z][a-z]{2,})\s+([A-Za-z][a-z\-]{1,})\b")


def normalize_organism_species(org_text: str) -> tuple[str, str]:
    """
    Return (two_word_species, extra_strain_note).

    Priority:
      1. Try abbreviated genus 'X. epithet' first if it appears before any
         full binomial; resolve via lookup.
      2. Fall back to first full binomial found.
    Genus is excluded if it is in _GENUS_SKIP.
    Salmonella serovars are normalised to Salmonella enterica.
    Returns 'X. epithet (genus unresolved)' when lookup is ambiguous/missing.
    """
    # Clean input
    text = _CONDITION_TAG_RE.sub("", org_text).strip()
    text = _LEADING_CODE_RE.sub("", text).strip()
    text = re.sub(r"\[Ref\.[^\]]*\]", "", text).strip()
    text = text.strip(" .,;()")

    if not text:
        return org_text[:60], ""

    abbr_m = _ABBREV_RE.search(text)
    full_m = _FULL_ORG_RE.search(text)

    use_abbr = (
        abbr_m is not None
        and (full_m is None or abbr_m.start() <= full_m.start())
    )

    genus: str | None = None
    epithet: str = ""

    if use_abbr and abbr_m:
        letter, epi = abbr_m.group(1), abbr_m.group(2)
        resolved = resolve_abbreviated_genus(letter, epi)
        if resolved:
            genus = resolved
            epithet = epi
        else:
            return f"{letter}. {epi} (genus unresolved)", ""

    if genus is None and full_m:
        pg = full_m.group(1)
        if pg not in _GENUS_SKIP and len(pg) >= 3:
            genus = pg
            epithet = full_m.group(2)
            # strip trailing non-alphabetic suffix (e.g. slash, dot)
            epithet = re.split(r"[^a-zA-Z\-]", epithet)[0].rstrip("-")

    if genus is None:
        return text[:60], ""

    if genus.lower() == "salmonella":
        return _normalize_salmonella(epithet, org_text)

    return f"{genus} {epithet}", ""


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
    r"|L\d{2,4}"
    r")",
    re.IGNORECASE,
)


def extract_strain_note(text: str) -> str:
    parts = [m.group(0).strip() for m in _STRAIN_RE.finditer(text)]
    return "; ".join(dict.fromkeys(parts)) if parts else ""


# ── fuzzy matching for 5 priority pathogens ───────────────────────────────────
_FUZZY_TARGETS: list[str] = [
    "Acinetobacter baumannii",
    "Neisseria gonorrhoeae",
    "Escherichia coli",
    "Salmonella enterica",
    "Klebsiella pneumoniae",
]
_FUZZY_MAX_DIST = 2

_FUZZY_RECORDS: list[dict] = []   # reset by main()


def fuzzy_match_target(
    peptide_id: str, raw_org_text: str, species: str
) -> tuple[str, dict | None]:
    """
    Check species against 5 priority targets (edit distance <= 2).
    Only fires when species is NOT already an exact match.
    Returns (possibly_updated_species, fuzzy_record_or_None).
    """
    s_lo = species.lower()
    for target in _FUZZY_TARGETS:
        if s_lo == target.lower():
            return species, None           # exact – no fuzzy
        d = edit_distance(s_lo, target.lower())
        if d <= _FUZZY_MAX_DIST:
            rec = {
                "peptide_id":      peptide_id,
                "raw_organism_text": raw_org_text[:120],
                "before_fuzzy":    species,
                "matched_to":      target,
                "edit_distance":   d,
            }
            return target, rec
    return species, None


# ── unit normalisation & conversion ──────────────────────────────────────────
def _norm_unit(raw: str) -> str:
    u = raw.strip().replace("µ", "u").replace("μ", "u").replace("Â", "").replace("–", "-")
    u = re.sub(r"\(.*", "", u).strip()
    u = re.sub(r";.*", "", u).strip()
    lo = u.lower()
    if lo in ("ug/ml", "ug/ml", "ug/ml", "mug/ml"):
        return "ug/mL"
    if lo == "mg/l":
        return "mg/L"
    if lo in ("mg/ml", "mg/ml"):
        return "mg/mL"
    if lo in ("ng/ml", "ng/ml"):
        return "ng/mL"
    if lo in ("um", "microm", "umol/l"):
        return "uM"
    if lo == "nm":
        return "nM"
    if lo == "mm":
        return "mM"
    if lo in ("pmol/ml", "pmol/ml"):
        return "pmol/mL"
    return u


def convert_to_ug_per_ml(
    value: float, unit_raw: str, mw: float | None
) -> tuple[float | None, str, str]:
    """Return (ug_per_ml, conversion_note, parse_status)."""
    unit = _norm_unit(unit_raw)
    lo = unit.lower().replace("µ", "u").replace("μ", "u")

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
    if lo == "pmol/ml":
        if mw is None:
            return None, "no sequence for MW", "no_sequence"
        return round(value * mw / 1_000_000.0, 6), "MW estimated from sequence", "parsed"
    return None, f"unit not convertible: {unit_raw}", "unit_not_convertible"


# ── MIC pattern ───────────────────────────────────────────────────────────────
_UNIT_ALT = (
    r"(?:m?[uµμ]g/m[Ll]"
    r"|mg/[Ll]"
    r"|ng/m[Ll]"
    r"|[µμu]mol/L|umol/L"
    r"|[µμu]M(?:\([^)]*\))?"
    r"|microM"
    r"|nM"
    r"|mM"
    r"|pmol/m[Ll]"
    r"|AU/[µμu]g|AU/ml)"
)
_MIC_RE = re.compile(
    r"\bMIC\s*"
    r"([=:≤≥<>≦≧]{0,2})\s*"
    r"(\d+\.?\d*)"
    r"(?:\s*[-–]\s*(\d+\.?\d*))?"
    r"\s*"
    r"(" + _UNIT_ALT + r")",
    re.IGNORECASE,
)

_OP_MAP = {"=": "=", ":": "=", "": "=",
           "<": "<", ">": ">", "≤": "≤", "≥": "≥",
           "≦": "≤", "≧": "≥"}


def _norm_op(raw: str) -> str:
    return _OP_MAP.get(raw.strip(), raw.strip() or "=")


# ── segment splitting & preamble stripping ────────────────────────────────────
def _split_top_level(text: str) -> list[str]:
    segments: list[str] = []
    depth = 0
    buf: list[str] = []
    for ch in text:
        if ch == "(":
            depth += 1; buf.append(ch)
        elif ch == ")":
            depth -= 1; buf.append(ch)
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


_PREAMBLE_RE = re.compile(r"^\s*(?:\[Ref\.[^\]]*\]|\[[^\]]*\])\s*", re.IGNORECASE)
_SECTION_HEADER_RE = re.compile(
    r"^(?:Gram-(?:positive|negative)\s+bacter(?:ium|ia)"
    r"|Human\s+pathogen(?:s)?"
    r"|Fungi|Virus(?:es)?|Archaea|Tumor\s+cells?"
    r"|PD|RD|PI|FA|Note|NOTE)\s*:\s*",
    re.IGNORECASE,
)


def _strip_preamble(text: str) -> str:
    text = _PREAMBLE_RE.sub("", text).strip()
    text = _SECTION_HEADER_RE.sub("", text, count=1).strip()
    return text


# ── main parser ───────────────────────────────────────────────────────────────
def _unparsed_row(
    peptide_id: str, source: str, raw_seg: str, org_text: str = ""
) -> dict:
    return {
        "peptide_id": peptide_id, "source": source,
        "organism_text": org_text or raw_seg[:120], "organism_species": "",
        "mic_value": None, "mic_low": None, "mic_high": None,
        "mic_unit_raw": "", "mic_operator": "", "mic_ug_per_ml": None,
        "conversion_note": "", "strain_note": "", "parse_status": "unparsed",
    }


def parse_target_organism(
    peptide_id: str, source: str, seq: str | None, raw_to: str
) -> list[dict]:
    """Parse one DRAMP Target_Organism string into MIC rows."""
    if not raw_to or not isinstance(raw_to, str):
        return []

    mw = estimate_mw(seq)
    results: list[dict] = []
    seen: set[str] = set()

    text = raw_to.replace("##", ";")
    for section in text.split(";"):
        section = _strip_preamble(section).strip()
        if not section:
            continue
        for seg in _split_top_level(section):
            seg = seg.strip(" .,")
            if not seg or not re.search(r"\bMIC\b", seg, re.I):
                continue

            mic_paren = re.search(r"\(MIC", seg, re.I)
            if mic_paren:
                org_text = seg[: mic_paren.start()].strip(" .,")
                mic_content = seg[mic_paren.start():]
            else:
                mic_direct = _MIC_RE.search(seg)
                if not mic_direct:
                    results.append(_unparsed_row(peptide_id, source, seg))
                    continue
                org_text = seg[: mic_direct.start()].strip(" .,")
                mic_content = seg[mic_direct.start():]

            mic_match = _MIC_RE.search(mic_content)
            if not mic_match:
                results.append(_unparsed_row(peptide_id, source, seg, org_text))
                continue

            op_raw = mic_match.group(1).strip()
            val1 = float(mic_match.group(2))
            val2_str = mic_match.group(3)
            unit_raw = mic_match.group(4).strip()

            if val2_str:
                val2 = float(val2_str)
                mic_low, mic_high = min(val1, val2), max(val1, val2)
                mic_value = math.sqrt(mic_low * mic_high)
                conv_extra = "geometric mean of range; "
                is_range = True
            else:
                mic_low = mic_high = mic_value = val1
                conv_extra = ""
                is_range = False

            operator = _norm_op(op_raw)
            ug_per_ml, conv_note, status = convert_to_ug_per_ml(mic_value, unit_raw, mw)
            if conv_extra:
                conv_note = conv_extra + conv_note

            org_clean, extra_strain = normalize_organism_species(org_text)

            # Fix: S. <serovar or 'salmonella'> that failed lookup → Salmonella enterica
            # Handles: "S. typhimorium", "S. salmonella", "S. enteritidis" etc.
            if "(genus unresolved)" in org_clean and org_clean.startswith("S. "):
                parts = org_clean.split()   # ["S.", "typhimorium", "(genus", "unresolved)"]
                if len(parts) >= 2:
                    epi_unresolved = parts[1]
                    epi_lo = epi_unresolved.lower()
                    sv_result: tuple[str, str, int] | None = None
                    if epi_lo == "salmonella":
                        sv_result = ("Salmonella enterica", "", 0)
                    else:
                        for _sv in _SALMONELLA_SEROVARS:
                            if edit_distance(epi_lo, _sv) <= 1:
                                sv_result = (
                                    "Salmonella enterica",
                                    f"serovar {_sv.capitalize()} (fuzzy from S. {epi_unresolved})",
                                    edit_distance(epi_lo, _sv),
                                )
                                break
                    if sv_result:
                        org_clean, _sv_extra, _sv_dist = sv_result
                        if _sv_extra:
                            extra_strain = (extra_strain + "; " + _sv_extra).strip("; ")
                        _FUZZY_RECORDS.append({
                            "peptide_id":        peptide_id,
                            "raw_organism_text": org_text[:120],
                            "before_fuzzy":      f"S. {epi_unresolved} (genus unresolved)",
                            "matched_to":        "Salmonella enterica",
                            "edit_distance":     _sv_dist,
                        })

            # Fuzzy match against 5 target pathogens
            org_clean, fuzzy_rec = fuzzy_match_target(peptide_id, org_text, org_clean)
            if fuzzy_rec:
                _FUZZY_RECORDS.append(fuzzy_rec)

            strain = extract_strain_note(org_text)
            if extra_strain:
                strain = (strain + "; " + extra_strain).strip("; ")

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


# ── pathogen coverage from parsed table ──────────────────────────────────────
# After proper normalisation, match on exact species name
_TARGET_SPECIES = [
    "Acinetobacter baumannii",
    "Neisseria gonorrhoeae",
    "Escherichia coli",
    "Salmonella enterica",
    "Klebsiella pneumoniae",
]
_TARGET_GENUS = {s.split()[0] for s in _TARGET_SPECIES}


def pathogen_mic_counts(
    mic_df: pd.DataFrame,
) -> dict[str, dict[str, int]]:
    """
    Return {pathogen: {"species": n, "genus": n}} for each of 5 target pathogens.
    Species match: exact organism_species == target.
    Genus match: organism_species starts with genus (first word of target).
    Only parsed rows counted.
    """
    parsed = mic_df[mic_df["parse_status"] == "parsed"].copy()
    parsed["spc_lo"] = parsed["organism_species"].str.lower().fillna("")
    parsed["genus_lo"] = parsed["spc_lo"].str.split().str[0].fillna("")

    counts: dict[str, dict[str, int]] = {}
    for target in _TARGET_SPECIES:
        t_lo = target.lower()
        genus_lo = target.split()[0].lower()
        sp_ids = parsed.loc[parsed["spc_lo"] == t_lo, "peptide_id"].nunique()
        ge_ids = parsed.loc[parsed["genus_lo"] == genus_lo, "peptide_id"].nunique()
        counts[target] = {"species": sp_ids, "genus": ge_ids}
    return counts


# ── main ─────────────────────────────────────────────────────────────────────
def main() -> None:
    import random

    global _FUZZY_RECORDS
    _FUZZY_RECORDS = []

    print("Loading DRAMP xlsx …")
    dramp = pd.read_excel(DRAMP_XLSX)

    # Build abbreviation lookup from all Target_Organism texts
    all_texts = dramp["Target_Organism"].dropna().tolist()
    print(f"Building abbreviation lookup from {len(all_texts):,} texts "
          f"(min_pair_freq={MIN_PAIR_FREQ}) …")
    lookup = build_abbreviation_lookup(all_texts, MIN_PAIR_FREQ)
    set_abbreviation_lookup(lookup)
    print(f"Lookup: {len(lookup):,} (letter, epithet) keys")

    print("Loading molecules from amr.db …")
    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql(
        "SELECT id, source_id, sequence FROM molecules WHERE source='dramp'", conn
    )
    conn.close()
    mol_map: dict[str, tuple[str, str | None]] = {
        row.source_id: (row.id, row.sequence)
        for row in mol_df.itertuples()
    }

    print(f"Parsing {len(dramp):,} DRAMP rows …")
    all_rows: list[dict] = []
    raw_map: dict[str, str] = {}

    for _, row in dramp.iterrows():
        dramp_id = str(row.get("DRAMP_ID", "")).strip()
        if not dramp_id:
            continue
        to_raw = row.get("Target_Organism")
        if not isinstance(to_raw, str) or not to_raw.strip():
            continue
        mol_id, seq = mol_map.get(dramp_id, (f"dramp_{dramp_id}", None))
        raw_map[mol_id] = to_raw
        all_rows.extend(parse_target_organism(mol_id, "dramp", seq, to_raw))

    mic_df = pd.DataFrame(all_rows)
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    mic_df.to_csv(OUT_CSV, index=False)
    print(f"\nWrote {len(mic_df):,} rows → {OUT_CSV}")

    # ── abbreviation stats ────────────────────────────────────────────────
    print_abbreviation_stats()

    # ── parse stats ───────────────────────────────────────────────────────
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

    print(f"\n── Unit counts ──────────────────────────────")
    for u, c in mic_df["mic_unit_raw"].value_counts().head(15).items():
        print(f"  {c:>6,}  {u!r}")

    print(f"\n── Operator counts ──────────────────────────")
    for op, c in mic_df["mic_operator"].value_counts().items():
        print(f"  {c:>6,}  {op!r}")

    print(f"\n── Top 25 unparsed segment text patterns ────")
    unparsed_texts = mic_df.loc[mic_df["parse_status"] == "unparsed", "organism_text"]
    for pat, c in Counter(t[:60].strip() for t in unparsed_texts).most_common(25):
        print(f"  {c:>4,}  {pat!r}")

    # ── fuzzy merges ──────────────────────────────────────────────────────
    fuzzy_df = pd.DataFrame(_FUZZY_RECORDS)
    if not fuzzy_df.empty:
        fuzzy_df.to_csv(FUZZY_CSV, index=False)
        print(f"\n── Fuzzy merges: {len(fuzzy_df):,} rows → {FUZZY_CSV}")
        sample_idx = random.sample(range(len(fuzzy_df)),
                                   min(20, len(fuzzy_df)))
        print("20 random fuzzy merges:")
        for i in sample_idx:
            r = fuzzy_df.iloc[i]
            print(f"  [{r['edit_distance']}d] {r['before_fuzzy']!r} "
                  f"→ {r['matched_to']!r}  |  raw: {r['raw_organism_text'][:60]!r}")
    else:
        print("\nNo fuzzy merges found.")

    # ── 20 random parsed rows ─────────────────────────────────────────────
    print(f"\n── 20 random parsed rows ────────────────────")
    parsed_df = mic_df[mic_df["parse_status"] == "parsed"].copy()
    molar_df = parsed_df[parsed_df["conversion_note"].str.contains("MW estimated", na=False)]
    range_df = parsed_df[parsed_df["mic_low"].notna()]
    strain_df = parsed_df[parsed_df["strain_note"].str.len() > 0]

    sample_ids: set[int] = set()
    showcase: list = []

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
    _add_sample(parsed_df[~parsed_df.index.isin(sample_ids)], 20 - len(showcase))

    for r in showcase:
        raw = raw_map.get(r["peptide_id"], "")[:100]
        mic_display = (r["mic_value"] if pd.notna(r.get("mic_value"))
                       else f"{r['mic_low']}-{r['mic_high']}")
        print(f"\n  ID: {r['peptide_id']}  species: {r['organism_species']!r}")
        print(f"  MIC: {r['mic_operator']}{mic_display} {r['mic_unit_raw']}"
              f"  →  {r['mic_ug_per_ml']} µg/mL  [{r['parse_status']}]")
        if r["conversion_note"]:
            print(f"  note: {r['conversion_note']}")
        if r["strain_note"]:
            print(f"  strain: {r['strain_note']}")
        print(f"  raw(100): {raw!r}")

    # ── per-pathogen comparison ───────────────────────────────────────────
    prev_species = {
        "Acinetobacter baumannii":  80,
        "Neisseria gonorrhoeae":     5,
        "Escherichia coli":       1908,
        "Salmonella enterica":     434,
        "Klebsiella pneumoniae":   288,
    }
    prev_genus = {
        "Acinetobacter baumannii": 138,
        "Neisseria gonorrhoeae":    7,
        "Escherichia coli":       1877,
        "Salmonella enterica":     443,
        "Klebsiella pneumoniae":   306,
    }

    new_counts = pathogen_mic_counts(mic_df)

    print(f"\n── Per-pathogen MIC coverage comparison ─────")
    print(f"  {'Pathogen':<30}  {'prev spp':>8}  {'new spp':>7}  {'Δspp':>5}"
          f"  {'prev gen':>8}  {'new gen':>7}  {'Δgen':>5}")
    for target in _TARGET_SPECIES:
        old_spp = prev_species[target]
        new_spp = new_counts[target]["species"]
        old_gen = prev_genus[target]
        new_gen = new_counts[target]["genus"]
        print(f"  {target:<30}  {old_spp:>8,}  {new_spp:>7,}  {new_spp-old_spp:>+5,}"
              f"  {old_gen:>8,}  {new_gen:>7,}  {new_gen-old_gen:>+5,}")

    print("""
Explanation of differences:
  Species counts (compared with v1 parse_mic.py):
  - A. baumannii: abbreviated "A. baumannii" now resolved via data-driven
    lookup (letter+epithet → unambiguous Acinetobacter). Typo forms like
    "Acetinobacter baumannii" (1 occurrence, < min_freq=5) are excluded.
    Any remaining fuzzy matches captured via edit_distance≤2.
  - Salmonella: the target is now "Salmonella enterica" rather than the genus.
    Serovars (typhimurium, enteritidis, etc.) are normalised to Salmonella
    enterica. Count may differ because the old code matched any "salmonella"
    substring while this version requires the parsed species to be
    "Salmonella enterica" or "Salmonella <serovar>" normalised to it.
  - E. coli / K. pneumoniae: the old _GENUS_EXPAND guessed E.→Escherichia
    and K.→Klebsiella unconditionally; the new lookup is equivalent for these
    but excludes erroneous data-entry binomials below min_pair_freq=5.
  Genus counts: include all species within that genus (e.g. all Salmonella
  entries regardless of whether they normalise to enterica or bongori).
""")


if __name__ == "__main__":
    main()

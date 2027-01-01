#!/usr/bin/env python3
"""Tests for parse_mic.py.  Run:  python test_parse_mic.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from parse_mic import (
    estimate_mw,
    convert_to_ug_per_ml,
    parse_target_organism,
    extract_strain_note,
    normalize_organism_species,
    build_abbreviation_lookup,
    set_abbreviation_lookup,
    fuzzy_match_target,
    edit_distance,
)

PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    ok = "PASS" if condition else "FAIL"
    (PASS if condition else FAIL).__class__  # side-effect-free reference
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"  [{ok}] {name}" + (f": {detail}" if detail else ""))


def almost_equal(a, b, tol: float = 1e-3) -> bool:
    if a is None or (isinstance(a, float) and math.isnan(a)):
        return False
    return abs(a - b) / max(abs(b), 1e-10) < tol


# ── Build test lookup from a synthetic corpus ─────────────────────────────────
# Each organism appears twice (min_pair_freq=1 for tests) so lookup includes it.
# "Staphylococcus simulans" AND "Streptococcus simulans" both in corpus
# → ('S','simulans') is deliberately ambiguous.
_TEST_CORPUS: list[str] = [
    # Enterococcus faecalis – E. faecalis → Enterococcus
    "Enterococcus faecalis (MIC=4 µg/ml)",
    "Enterococcus faecalis (MIC=8 µg/ml)",
    # Candida albicans – C. albicans → Candida
    "Candida albicans (MIC=16 µg/ml)",
    "Candida albicans (MIC=32 µg/ml)",
    "Candida tropicalis (MIC=8 µg/ml)",
    "Candida tropicalis (MIC=4 µg/ml)",
    # Listeria monocytogenes – L. monocytogenes → Listeria
    "Listeria monocytogenes (MIC=2 µg/ml)",
    "Listeria monocytogenes (MIC=4 µg/ml)",
    "Listeria innocua (MIC=1 µg/ml)",
    "Listeria innocua (MIC=2 µg/ml)",
    # Proteus mirabilis – P. mirabilis → Proteus (not Pseudomonas)
    "Proteus mirabilis (MIC=8 µg/ml)",
    "Proteus mirabilis (MIC=16 µg/ml)",
    # Pseudomonas aeruginosa – P. aeruginosa → Pseudomonas (not Proteus)
    "Pseudomonas aeruginosa (MIC=4 µg/ml)",
    "Pseudomonas aeruginosa (MIC=8 µg/ml)",
    # Aeromonas salmonicida – A. salmonicida → Aeromonas (never Acinetobacter)
    "Aeromonas salmonicida (MIC=1 µg/ml)",
    "Aeromonas salmonicida (MIC=2 µg/ml)",
    # Acinetobacter baumannii – A. baumannii → Acinetobacter (different epithet than salmonicida)
    "Acinetobacter baumannii (MIC=2 µg/ml)",
    "Acinetobacter baumannii (MIC=4 µg/ml)",
    # Staphylococcus aureus – S. aureus → Staphylococcus
    "Staphylococcus aureus (MIC=1 µg/ml)",
    "Staphylococcus aureus (MIC=2 µg/ml)",
    # Deliberately ambiguous: S. simulans could be Staph or Strep
    "Staphylococcus simulans (MIC=8 µg/ml)",
    "Staphylococcus simulans (MIC=4 µg/ml)",
    "Streptococcus simulans (MIC=8 µg/ml)",
    "Streptococcus simulans (MIC=4 µg/ml)",
    # Salmonella serovars
    "Salmonella Typhimurium (MIC=4 µg/ml)",
    "Salmonella Typhimurium (MIC=8 µg/ml)",
    "Salmonella Enteritidis (MIC=8 µg/ml)",
    "Salmonella Enteritidis (MIC=4 µg/ml)",
    "Salmonella enterica (MIC=4 µg/ml)",
    "Salmonella enterica (MIC=8 µg/ml)",
    # E. coli, K. pneumoniae, N. gonorrhoeae
    "Escherichia coli (MIC=8 µg/ml)",
    "Escherichia coli (MIC=4 µg/ml)",
    "Klebsiella pneumoniae (MIC=4 µg/ml)",
    "Klebsiella pneumoniae (MIC=8 µg/ml)",
    "Neisseria gonorrhoeae (MIC=2 µg/ml)",
    "Neisseria gonorrhoeae (MIC=4 µg/ml)",
]

_TEST_LOOKUP = build_abbreviation_lookup(_TEST_CORPUS, min_pair_freq=1)
set_abbreviation_lookup(_TEST_LOOKUP)

SEQ = "ACDEFGHIKLMNPQRSTVWY"     # 20 aa, ~2190 Da

# ── TC01: S. aureus → Staphylococcus ─────────────────────────────────────────
print("\nTC01: S. aureus → Staphylococcus (not Streptococcus)")
sp, _ = normalize_organism_species("S. aureus ATCC 25923")
check("resolves to Staphylococcus aureus", sp == "Staphylococcus aureus", sp)

# ── TC02: S. typhimurium → Salmonella enterica ───────────────────────────────
print("\nTC02: S. typhimurium → Salmonella enterica (serovar in strain_note)")
rows = parse_target_organism("p_tc02", "dramp", SEQ,
                             "Salmonella typhimurium ATCC 14028 (MIC=4 µg/ml)")
check("one row returned", len(rows) == 1)
check("species = Salmonella enterica", rows[0]["organism_species"] == "Salmonella enterica",
      rows[0]["organism_species"])
check("serovar in strain_note", "Typhimurium" in rows[0]["strain_note"],
      rows[0]["strain_note"])

# ── TC03: abbreviated S. typhimurium ─────────────────────────────────────────
print("\nTC03: abbreviated S. typhimurium → Salmonella enterica")
sp2, extra2 = normalize_organism_species("S. typhimurium 14028")
check("resolves to Salmonella enterica", sp2 == "Salmonella enterica", sp2)
check("serovar in extra strain", "Typhimurium" in extra2, extra2)

# ── TC04: E. faecalis → Enterococcus ─────────────────────────────────────────
print("\nTC04: E. faecalis → Enterococcus (not Escherichia)")
sp4, _ = normalize_organism_species("E. faecalis JCM 5803")
check("resolves to Enterococcus faecalis", sp4 == "Enterococcus faecalis", sp4)

# ── TC05: C. albicans → Candida ──────────────────────────────────────────────
print("\nTC05: C. albicans → Candida")
sp5, _ = normalize_organism_species("C. albicans TIMM 1768")
check("resolves to Candida albicans", sp5 == "Candida albicans", sp5)

# ── TC06: L. monocytogenes → Listeria ────────────────────────────────────────
print("\nTC06: L. monocytogenes → Listeria")
sp6, _ = normalize_organism_species("L. monocytogenes ATCC 19115")
check("resolves to Listeria monocytogenes", sp6 == "Listeria monocytogenes", sp6)

# ── TC07: P. mirabilis → Proteus ─────────────────────────────────────────────
print("\nTC07: P. mirabilis → Proteus (not Pseudomonas)")
sp7, _ = normalize_organism_species("P. mirabilis ATCC 25933")
check("resolves to Proteus mirabilis", sp7 == "Proteus mirabilis", sp7)
check("NOT Pseudomonas mirabilis", "Pseudomonas" not in sp7)

# ── TC08: A. salmonicida → Aeromonas (never Acinetobacter) ───────────────────
print("\nTC08: A. salmonicida → Aeromonas (or unresolved; never Acinetobacter)")
sp8, _ = normalize_organism_species("A. salmonicida ATCC 14715")
check("NOT Acinetobacter salmonicida", "Acinetobacter" not in sp8)
check("Aeromonas or unresolved",
      sp8 == "Aeromonas salmonicida" or "(genus unresolved)" in sp8, sp8)

# ── TC09: ambiguous abbreviation stays unresolved ────────────────────────────
print("\nTC09: S. simulans → ambiguous (Staphylococcus OR Streptococcus)")
sp9, _ = normalize_organism_species("S. simulans")
check("contains 'genus unresolved'", "(genus unresolved)" in sp9, sp9)
check("NOT counted as Staphylococcus", "Staphylococcus" not in sp9)
check("NOT counted as Streptococcus", "Streptococcus" not in sp9)

# ── TC10: strain text stays out of organism_species ──────────────────────────
print("\nTC10: strain text stays out of organism_species, goes to strain_note")
rows10 = parse_target_organism(
    "p_tc10", "dramp", SEQ,
    "Staphylococcus aureus ATCC 25923 (MRSA) (MIC=8 µg/ml)"
)
check("one row", len(rows10) == 1)
r10 = rows10[0]
check("species = Staphylococcus aureus", r10["organism_species"] == "Staphylococcus aureus")
check("MRSA in strain_note", "MRSA" in r10["strain_note"])
check("ATCC in strain_note", "ATCC" in r10["strain_note"])
check("ATCC NOT in organism_species", "ATCC" not in r10["organism_species"])
check("25923 NOT in organism_species", "25923" not in r10["organism_species"])

# ── TC11: Salmonella Enteritidis → Salmonella enterica ───────────────────────
print("\nTC11: Salmonella Enteritidis → Salmonella enterica")
sp11, ex11 = normalize_organism_species("Salmonella Enteritidis 1")
check("species = Salmonella enterica", sp11 == "Salmonella enterica", sp11)
check("serovar Enteritidis in extra", "Enteritidis" in ex11, ex11)

# ── TC12: Salmonella enterica ser. Typhimurium ────────────────────────────────
print("\nTC12: Salmonella enterica ser. Typhimurium → serovar in strain_note")
rows12 = parse_target_organism(
    "p_tc12", "dramp", SEQ,
    "Salmonella enterica ser. Typhimurium 14028 (MIC=4 µg/ml)"
)
check("one row", len(rows12) == 1)
check("species Salmonella enterica", rows12[0]["organism_species"] == "Salmonella enterica",
      rows12[0]["organism_species"])
check("Typhimurium in strain_note", "Typhimurium" in rows12[0]["strain_note"],
      rows12[0]["strain_note"])

# ── TC13: fuzzy match – Acinetobacter baumanii (typo) ────────────────────────
print("\nTC13: fuzzy – Acinetobacter baumanii → Acinetobacter baumannii (d=1)")
sp_before = "Acinetobacter baumanii"
sp_after, rec = fuzzy_match_target("p_tc13", "Acinetobacter baumanii", sp_before)
check("matched to Acinetobacter baumannii", sp_after == "Acinetobacter baumannii", sp_after)
check("fuzzy record returned", rec is not None)
check("edit_distance == 1", rec is not None and rec["edit_distance"] == 1)

# ── TC14: fuzzy match – Klebsiella pneumonia (missing 'e') ───────────────────
print("\nTC14: fuzzy – Klebsiella pneumonia → Klebsiella pneumoniae (d=1)")
sp14, rec14 = fuzzy_match_target("p_tc14", "Klebsiella pneumonia", "Klebsiella pneumonia")
check("matched to Klebsiella pneumoniae", sp14 == "Klebsiella pneumoniae", sp14)
check("edit_distance == 1", rec14 is not None and rec14["edit_distance"] == 1)

# ── TC15: fuzzy match – Neisseria gonorrhea (d=2) ────────────────────────────
print("\nTC15: fuzzy – Neisseria gonorrhea → Neisseria gonorrhoeae (d=2)")
d15 = edit_distance("neisseria gonorrhea", "neisseria gonorrhoeae")
check("edit_distance == 2", d15 == 2, str(d15))
sp15, rec15 = fuzzy_match_target("p_tc15", "Neisseria gonorrhea", "Neisseria gonorrhea")
check("matched to Neisseria gonorrhoeae", sp15 == "Neisseria gonorrhoeae", sp15)

# ── TC16: fuzzy does NOT fire for non-targets ─────────────────────────────────
print("\nTC16: fuzzy – Pseudomonas aeruginos (d=1) does NOT match any target")
sp16, rec16 = fuzzy_match_target("p_tc16", "Pseudomonas aeruginos", "Pseudomonas aeruginos")
check("no fuzzy match for non-target genus", sp16 == "Pseudomonas aeruginos")
check("rec is None", rec16 is None)

# ── TC17: exact match does NOT produce fuzzy record ──────────────────────────
print("\nTC17: exact Acinetobacter baumannii → no fuzzy record")
sp17, rec17 = fuzzy_match_target("p_tc17", "Acinetobacter baumannii",
                                  "Acinetobacter baumannii")
check("species unchanged", sp17 == "Acinetobacter baumannii")
check("rec is None (exact → no fuzzy)", rec17 is None)

# ── TC18: molar conversion – µM with MW ──────────────────────────────────────
print("\nTC18: µM conversion with MW")
mw = estimate_mw("ACDEFGHIK")
ug, note, status = convert_to_ug_per_ml(10.0, "µM", mw)
check("status parsed", status == "parsed")
check("10 µM uses MW/1000", almost_equal(ug, 10.0 * mw / 1000.0))
check("conversion note mentions MW", "MW estimated from sequence" in note)

# ── TC19: range 2-8 µg/ml → geometric mean ───────────────────────────────────
print("\nTC19: range 2-8 µg/ml → geometric mean")
rows19 = parse_target_organism("p_tc19", "dramp", SEQ,
                               "Bacillus subtilis (MIC=2-8 µg/ml)")
check("one row", len(rows19) == 1)
r19 = rows19[0]
check("mic_low 2.0", r19["mic_low"] == 2.0)
check("mic_high 8.0", r19["mic_high"] == 8.0)
check("mic_ug_per_ml = geom mean", almost_equal(r19["mic_ug_per_ml"], math.sqrt(2 * 8)))

# ── TC20: operator > stored, not dropped ─────────────────────────────────────
print("\nTC20: operator > stored (not dropped)")
rows20 = parse_target_organism("p_tc20", "dramp", SEQ,
                               "Staphylococcus aureus (MIC>80 µg/ml)")
check("one row", len(rows20) == 1)
check("operator >", rows20[0]["mic_operator"] == ">")
check("mic_value 80", rows20[0]["mic_value"] == 80.0)

# ── TC21: mg/L → µg/mL 1:1 ───────────────────────────────────────────────────
print("\nTC21: mg/L → µg/mL (1:1)")
ug21, _, status21 = convert_to_ug_per_ml(8.0, "mg/L", None)
check("8 mg/L = 8 µg/mL", almost_equal(ug21, 8.0))
check("status parsed", status21 == "parsed")

# ── TC22: estimate_mw sanity ──────────────────────────────────────────────────
print("\nTC22: estimate_mw")
check("AAAA MW ≈ 302.33", almost_equal(estimate_mw("AAAA"), 302.33, tol=0.01))
check("None seq → None", estimate_mw(None) is None)
check("empty seq → None", estimate_mw("") is None)

# ── TC23: Salmonella bongori stays as-is ─────────────────────────────────────
print("\nTC23: Salmonella bongori not mapped to enterica")
sp23, ex23 = normalize_organism_species("Salmonella bongori ATCC 43975")
check("species = Salmonella bongori", sp23 == "Salmonella bongori", sp23)
check("no serovar extra", ex23 == "", ex23)

# ── TC24: A. baumannii (abbreviated) resolves via test lookup ────────────────
print("\nTC24: A. baumannii → Acinetobacter (abbreviated, via lookup)")
sp24, _ = normalize_organism_species("A. baumannii MDR-1")
check("resolves to Acinetobacter baumannii", sp24 == "Acinetobacter baumannii", sp24)

# ── TC25: edit_distance basics ────────────────────────────────────────────────
print("\nTC25: edit_distance basics")
check("identical strings = 0", edit_distance("abc", "abc") == 0)
check("one insert = 1", edit_distance("abc", "abcd") == 1)
check("one substitution = 1", edit_distance("baumanii", "baumannii") == 1)
check("two inserts = 2", edit_distance("gonorrhea", "gonorrhoeae") == 2)

# ── TC26: S. typhimorium (unresolved) → Salmonella enterica via serovar fallback
print("\nTC26: S. typhimorium (unresolved) → Salmonella enterica (serovar fuzzy fallback)")
rows26 = parse_target_organism(
    "p_tc26", "dramp", SEQ,
    "S. typhimorium ATCC 14028 (MIC=4 µg/ml)"
)
check("one row", len(rows26) == 1)
check("species = Salmonella enterica", rows26[0]["organism_species"] == "Salmonella enterica",
      rows26[0]["organism_species"])
check("serovar in strain_note", "serovar" in rows26[0]["strain_note"].lower(),
      rows26[0]["strain_note"])

# ── TC27: S. salmonella → Salmonella enterica (genus == epithet fallback) ─────
print("\nTC27: S. salmonella → Salmonella enterica")
rows27 = parse_target_organism(
    "p_tc27", "dramp", SEQ,
    "S. salmonella (MIC=8 µg/ml)"
)
check("one row", len(rows27) == 1)
check("species = Salmonella enterica",
      rows27[0]["organism_species"] == "Salmonella enterica",
      rows27[0]["organism_species"])

# ── Unresolved count from saved CSV (if present) ──────────────────────────────
_csv_path = Path(__file__).parent / "data" / "peptide_mic.csv"
if _csv_path.exists():
    _mic = pd.read_csv(_csv_path)
    _unresolved = _mic["organism_species"].str.contains("genus unresolved", na=False).sum()
    print(f"\nUnresolved rows in data/peptide_mic.csv: {_unresolved:,} "
          f"(out of {len(_mic):,} total)")
else:
    print("\ndata/peptide_mic.csv not found – run parse_mic.py first to see unresolved count")

# ── Summary ───────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*55}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED")
    sys.exit(1)
else:
    print("All tests passed.")

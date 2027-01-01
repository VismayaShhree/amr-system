#!/usr/bin/env python3
"""Tests for parse_mic.py.  Run:  python test_parse_mic.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

# Import from sibling script
sys.path.insert(0, str(Path(__file__).parent))
from parse_mic import (
    estimate_mw,
    convert_to_ug_per_ml,
    parse_target_organism,
    extract_strain_note,
    normalize_organism,
)

PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"  [{status}] {name}" + (f": {detail}" if detail else ""))


def almost_equal(a: float | None, b: float, tol: float = 1e-3) -> bool:
    if a is None:
        return False
    return abs(a - b) / max(abs(b), 1e-10) < tol


# ── TC01: simple ug/ml exact value ──────────────────────────────────────────
print("\nTC01: simple µg/ml – no conversion needed")
rows = parse_target_organism(
    "p001", "dramp", "ACDEFGHIKLMNPQRSTVWY",
    "Staphylococcus aureus ATCC 25923 (MIC=4 µg/ml)"
)
check("one row returned", len(rows) == 1)
r = rows[0]
check("parse_status parsed", r["parse_status"] == "parsed")
check("mic_value 4.0", r["mic_value"] == 4.0)
check("mic_ug_per_ml 4.0", r["mic_ug_per_ml"] == 4.0)
check("operator =", r["mic_operator"] == "=")
check("no conversion note", r["conversion_note"] == "")

# ── TC02: mg/L (direct 1:1 to µg/mL) ───────────────────────────────────────
print("\nTC02: mg/L → µg/mL (1:1 conversion)")
ug, note, status = convert_to_ug_per_ml(8.0, "mg/L", None)
check("8 mg/L = 8 µg/mL", almost_equal(ug, 8.0))
check("status parsed", status == "parsed")
check("no conversion note", note == "")

# ── TC03: µM with MW – molar conversion ─────────────────────────────────────
print("\nTC03: µM with known MW")
seq = "ACDEFGHIK"          # ~1016 Da
mw = estimate_mw(seq)
check("MW > 900", mw is not None and mw > 900)
ug, note, status = convert_to_ug_per_ml(10.0, "µM", mw)
check("10 µM converted", status == "parsed")
check("10 µM uses MW/1000", almost_equal(ug, 10.0 * mw / 1000.0))
check("conversion note mentions MW", "MW estimated from sequence" in note)

# ── TC04: µM without sequence → no_sequence ─────────────────────────────────
print("\nTC04: µM without sequence – no_sequence status")
ug4, note4, status4 = convert_to_ug_per_ml(5.0, "µM", None)
check("status no_sequence", status4 == "no_sequence")
check("ug_per_ml is None", ug4 is None)

# ── TC05: nM conversion ──────────────────────────────────────────────────────
print("\nTC05: nM conversion")
mw5 = 2000.0
ug5, note5, status5 = convert_to_ug_per_ml(500.0, "nM", mw5)
expected5 = 500.0 * 2000.0 / 1_000_000.0   # = 1.0 µg/mL
check("500 nM at MW 2000 = 1.0 µg/mL", almost_equal(ug5, expected5))
check("status parsed", status5 == "parsed")

# ── TC06: mM conversion ──────────────────────────────────────────────────────
print("\nTC06: mM conversion")
mw6 = 1000.0
ug6, note6, status6 = convert_to_ug_per_ml(2.0, "mM", mw6)
expected6 = 2.0 * 1000.0    # = 2000.0 µg/mL
check("2 mM at MW 1000 = 2000 µg/mL", almost_equal(ug6, expected6))
check("status parsed", status6 == "parsed")

# ── TC07: range in µg/ml ─────────────────────────────────────────────────────
print("\nTC07: range 2-8 µg/ml → geometric mean")
rows7 = parse_target_organism(
    "p007", "dramp", "ACDEFGHIKLM",
    "Bacillus subtilis (MIC=2-8 µg/ml)"
)
check("one row returned", len(rows7) == 1)
r7 = rows7[0]
check("mic_low 2.0", r7["mic_low"] == 2.0)
check("mic_high 8.0", r7["mic_high"] == 8.0)
check("mic_ug_per_ml = geom mean", almost_equal(r7["mic_ug_per_ml"], math.sqrt(2 * 8)))
check("conversion note mentions range", "geometric mean of range" in r7["conversion_note"])

# ── TC08: range in µM with MW → geometric mean then molar conversion ─────────
print("\nTC08: range 0.1-1.6 µM + MW")
seq8 = "ACDEFGHIKLMNPQ"
mw8 = estimate_mw(seq8)
rows8 = parse_target_organism(
    "p008", "dramp", seq8,
    "L. ivanovii DMST 9012 (MIC=0.1-1.6 uM)"
)
check("one row returned", len(rows8) == 1)
r8 = rows8[0]
check("is range", r8["mic_low"] == 0.1 and r8["mic_high"] == 1.6)
geom8 = math.sqrt(0.1 * 1.6)
expected8 = geom8 * mw8 / 1000.0
check("ug_per_ml uses geom mean × MW/1000", almost_equal(r8["mic_ug_per_ml"], expected8))
check("conversion note has both", "geometric mean of range" in r8["conversion_note"] and
      "MW estimated from sequence" in r8["conversion_note"])

# ── TC09: operator ≤ (inequality, stored, not dropped) ──────────────────────
print("\nTC09: operator ≤ – stored, not converted differently")
rows9 = parse_target_organism(
    "p009", "dramp", "ACDKLMNPQRSTVWY",
    "Staphylococcus aureus ATCC6538P (MIC≤0.13 μg/ml)"
)
check("one row returned", len(rows9) == 1)
r9 = rows9[0]
check("operator ≤", r9["mic_operator"] == "≤")
check("mic_value 0.13", r9["mic_value"] == 0.13)
check("mic_ug_per_ml 0.13", r9["mic_ug_per_ml"] == 0.13)

# ── TC10: operator > – stored, not dropped ──────────────────────────────────
print("\nTC10: operator > – stored, not dropped")
rows10 = parse_target_organism(
    "p010", "dramp", "ACDEFGH",
    "Staphylococcus aureus (MIC>80 µM)"
)
check("one row returned", len(rows10) == 1)
r10 = rows10[0]
check("operator >", r10["mic_operator"] == ">")
check("mic_value 80", r10["mic_value"] == 80.0)
check("ug_per_ml still computed", r10["mic_ug_per_ml"] is not None)  # computed but flagged

# ── TC11: strain note – MRSA, ATCC ──────────────────────────────────────────
print("\nTC11: strain note extraction – MRSA + ATCC")
strain11 = extract_strain_note("L1400 S. aureus MRSA ATCC 33591")
check("MRSA in strain_note", "MRSA" in strain11)
check("ATCC in strain_note", "ATCC" in strain11)

# ── TC12: full row with MRSA strain text ────────────────────────────────────
print("\nTC12: full parse with MRSA strain text")
rows12 = parse_target_organism(
    "p012", "dramp", "ACDEFGHIKLMNPQRSTVWY",
    "Human pathogens: L1400 S. aureus MRSA (MIC≤0.13 μg/ml)"
)
check("one row returned", len(rows12) == 1)
r12 = rows12[0]
check("MRSA in strain_note", "MRSA" in r12["strain_note"])
check("L1400 in strain_note", "L1400" in r12["strain_note"])
check("mic_operator ≤", r12["mic_operator"] == "≤")

# ── TC13: AU/µg unit – not convertible ──────────────────────────────────────
print("\nTC13: AU/µg – unit_not_convertible")
ug13, note13, status13 = convert_to_ug_per_ml(8.0, "AU/µg", None)
check("status unit_not_convertible", status13 == "unit_not_convertible")
check("ug_per_ml is None", ug13 is None)
check("note mentions unit", "AU" in note13)

# ── TC14: no MIC pattern → empty result ─────────────────────────────────────
print("\nTC14: no MIC pattern → no rows returned")
rows14 = parse_target_organism(
    "p014", "dramp", "ACDEFGH",
    "Gram-positive bacteria: Bacillus subtilis, Staphylococcus aureus"
)
check("zero rows returned", len(rows14) == 0)

# ── TC15: multiple organisms, only some with MIC ────────────────────────────
print("\nTC15: mixed – only organisms with MIC get rows")
rows15 = parse_target_organism(
    "p015", "dramp", "ACDEFGHIKLMNPQRSTVWY",
    "Staphylococcus aureus (MIC=8 µg/ml), Bacillus subtilis, "
    "Escherichia coli (MIC=16 µg/ml)"
)
species15 = {r["organism_species"] for r in rows15}
check("two rows (S. aureus and E. coli)", len(rows15) == 2)
check("Staphylococcus aureus present", "Staphylococcus aureus" in species15)
check("Escherichia coli present", "Escherichia coli" in species15)

# ── TC16: estimate_mw basic sanity ──────────────────────────────────────────
print("\nTC16: estimate_mw sanity")
mw_ala4 = estimate_mw("AAAA")   # 4 × 71.0788 + 18.015 = 302.33
check("AAAA MW ≈ 302.33", almost_equal(mw_ala4, 302.33, tol=0.01))
check("empty seq → None", estimate_mw("") is None)
check("None seq → None", estimate_mw(None) is None)

# ── TC17: µmol/L treated same as µM ─────────────────────────────────────────
print("\nTC17: µmol/L ≡ µM")
mw17 = 1000.0
ug17a, _, _ = convert_to_ug_per_ml(1.0, "µmol/L", mw17)
ug17b, _, _ = convert_to_ug_per_ml(1.0, "µM", mw17)
check("µmol/L == µM conversion", almost_equal(ug17a, ug17b))

# ── TC18: mg/ml (plant juice context) – ×1000 ───────────────────────────────
print("\nTC18: mg/ml = 1000 × µg/mL")
ug18, _, status18 = convert_to_ug_per_ml(5.0, "mg/ml", None)
check("5 mg/ml = 5000 µg/mL", almost_equal(ug18, 5000.0))
check("status parsed", status18 == "parsed")

# ── TC19: dedup – same organism twice in one string → one row ───────────────
print("\nTC19: dedup – same species appears twice → one row")
rows19 = parse_target_organism(
    "p019", "dramp", "ACDEFGHIKLMNPQRSTVWY",
    "Staphylococcus aureus (MIC=8 µg/ml), S. aureus (MIC=16 µg/ml)"
)
steph_rows = [r for r in rows19 if "aureus" in r["organism_species"].lower()]
check("only one S. aureus row (dedup on normalized name)", len(steph_rows) == 1)

# ── TC20: ## section separator – both sections parsed ──────────────────────
print("\nTC20: ## section separator")
rows20 = parse_target_organism(
    "p020", "dramp", "ACDEFGHIKLMNPQRSTVWY",
    "Gram-positive bacteria: Staphylococcus aureus (MIC=4 µg/ml)."
    "##Gram-negative bacteria: Escherichia coli (MIC=8 µg/ml)."
)
species20 = {r["organism_species"] for r in rows20}
check("two rows from two sections", len(rows20) == 2)
check("S. aureus from section 1", "Staphylococcus aureus" in species20)
check("E. coli from section 2", "Escherichia coli" in species20)


# ── Summary ──────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*50}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED – see [FAIL] lines above")
    sys.exit(1)
else:
    print("All tests passed.")

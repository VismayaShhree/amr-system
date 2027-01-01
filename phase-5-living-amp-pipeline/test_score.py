#!/usr/bin/env python3
"""Tests for score.py.  Run:  python test_score.py"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from score import (
    MIC_CUTOFF,
    EXACT_OPS,
    is_resistant_strain,
    score_pathogen,
)

PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    ok = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"  [{ok}] {name}" + (f": {detail}" if detail else ""))


# ── Shared mock molecules table ───────────────────────────────────────────────
# dramp_A and apd_A share the same sequence → should merge into one record
_MOL_DF = pd.DataFrame([
    {"id": "dramp_A", "source": "dramp", "sequence": "ACDEFGHIKLM",
     "length": 11, "mol_type": "peptide"},
    {"id": "apd_A",  "source": "apd",  "sequence": "ACDEFGHIKLM",
     "length": 11, "mol_type": "peptide"},
    {"id": "dramp_B", "source": "dramp", "sequence": "WKWKWKWK",
     "length": 8, "mol_type": "peptide"},
    {"id": "dramp_C", "source": "dramp", "sequence": "RRLLRRLL",
     "length": 8, "mol_type": "peptide"},
    {"id": "dramp_D", "source": "dramp", "sequence": "GLLDLLKK",
     "length": 8, "mol_type": "peptide"},
])

# ── TC01: same-sequence merge across DRAMP and APD ───────────────────────────
print("\nTC01: same-sequence merge – dramp_A and apd_A share sequence")
_mic01 = pd.DataFrame([{
    "peptide_id": "dramp_A", "source": "dramp",
    "organism_species": "Escherichia coli",
    "organism_text": "Escherichia coli ATCC 25922",
    "mic_operator": "=", "mic_ug_per_ml": 4.0, "mic_value": 4.0,
    "strain_note": "", "conversion_note": "", "parse_status": "parsed",
}])
result01 = score_pathogen("Escherichia coli", _mic01, _MOL_DF)
check("one record (merged by sequence)", len(result01) == 1)
r01 = result01.iloc[0]
check("dramp_A in peptide_ids", "dramp_A" in r01["peptide_ids"])
check("apd_A in peptide_ids", "apd_A" in r01["peptide_ids"])
check("sources contains apd", "apd" in r01["sources"])
check("sources contains dramp", "dramp" in r01["sources"])
check("tier B (<=cutoff, not resistant)", r01["tier"] == "B", r01["tier"])
check("best_mic 4.0", r01["best_mic_ug_ml"] == 4.0)

# ── TC02: operator-only MIC (>) → Unranked ───────────────────────────────────
print("\nTC02: only '>' operator → Unranked")
_mic02 = pd.DataFrame([{
    "peptide_id": "dramp_B", "source": "dramp",
    "organism_species": "Escherichia coli",
    "organism_text": "Escherichia coli",
    "mic_operator": ">", "mic_ug_per_ml": 64.0, "mic_value": 64.0,
    "strain_note": "", "conversion_note": "", "parse_status": "parsed",
}])
result02 = score_pathogen("Escherichia coli", _mic02, _MOL_DF)
check("one record", len(result02) == 1)
check("tier Unranked (no exact-operator MIC)", result02.iloc[0]["tier"] == "Unranked",
      result02.iloc[0]["tier"])

# ── TC03: resistant strain flag → tier A ─────────────────────────────────────
print("\nTC03: MIC <= cutoff on MRSA → tier A")
_mic03 = pd.DataFrame([{
    "peptide_id": "dramp_C", "source": "dramp",
    "organism_species": "Acinetobacter baumannii",
    "organism_text": "Acinetobacter baumannii MDR-1",
    "mic_operator": "=", "mic_ug_per_ml": 2.0, "mic_value": 2.0,
    "strain_note": "MDR", "conversion_note": "", "parse_status": "parsed",
}])
result03 = score_pathogen("Acinetobacter baumannii", _mic03, _MOL_DF)
check("one record", len(result03) == 1)
check("tier A (resistant + MIC <= cutoff)", result03.iloc[0]["tier"] == "A",
      result03.iloc[0]["tier"])
check("resistant_strain_flag True", result03.iloc[0]["resistant_strain_flag"])

# ── TC04: MIC cutoff respected – above cutoff → C ────────────────────────────
print(f"\nTC04: MIC above MIC_CUTOFF ({MIC_CUTOFF}) → tier C")
_mic04 = pd.DataFrame([
    {
        "peptide_id": "dramp_D", "source": "dramp",
        "organism_species": "Klebsiella pneumoniae",
        "organism_text": "Klebsiella pneumoniae ATCC 13883",
        "mic_operator": "=", "mic_ug_per_ml": MIC_CUTOFF + 0.001, "mic_value": MIC_CUTOFF + 0.001,
        "strain_note": "", "conversion_note": "", "parse_status": "parsed",
    },
])
result04 = score_pathogen("Klebsiella pneumoniae", _mic04, _MOL_DF)
check("one record", len(result04) == 1)
check(f"tier C (MIC > {MIC_CUTOFF})", result04.iloc[0]["tier"] == "C",
      result04.iloc[0]["tier"])

# ── TC05: at exactly MIC_CUTOFF → B (not C) ──────────────────────────────────
print(f"\nTC05: MIC == MIC_CUTOFF ({MIC_CUTOFF}) → tier B (not C)")
_mic05 = pd.DataFrame([{
    "peptide_id": "dramp_D", "source": "dramp",
    "organism_species": "Klebsiella pneumoniae",
    "organism_text": "Klebsiella pneumoniae",
    "mic_operator": "=", "mic_ug_per_ml": MIC_CUTOFF, "mic_value": MIC_CUTOFF,
    "strain_note": "", "conversion_note": "", "parse_status": "parsed",
}])
result05 = score_pathogen("Klebsiella pneumoniae", _mic05, _MOL_DF)
check("tier B at exactly MIC_CUTOFF", result05.iloc[0]["tier"] == "B",
      result05.iloc[0]["tier"])

# ── TC06: molar-flag carried through ─────────────────────────────────────────
print("\nTC06: mw_estimated_flag from conversion_note")
_mic06 = pd.DataFrame([{
    "peptide_id": "dramp_A", "source": "dramp",
    "organism_species": "Salmonella enterica",
    "organism_text": "Salmonella enterica",
    "mic_operator": "=", "mic_ug_per_ml": 3.5, "mic_value": 3.5,
    "strain_note": "", "conversion_note": "MW estimated from sequence",
    "parse_status": "parsed",
}])
result06 = score_pathogen("Salmonella enterica", _mic06, _MOL_DF)
check("mw_estimated_flag True", result06.iloc[0]["mw_estimated_flag"])
check("tier B (<=cutoff, molar)", result06.iloc[0]["tier"] == "B")

# ── TC07: resistant keyword in organism_text (not strain_note) ────────────────
print("\nTC07: resistant keyword in organism_text → tier A")
check("'resistant' detected in organism_text",
      is_resistant_strain(None, "Acinetobacter baumannii carbapenem-resistant strain"))
check("'MRSA' detected in strain_note",
      is_resistant_strain("MRSA", None))
check("'clinical isolate' detected",
      is_resistant_strain("clinical isolate", None))
check("clean strain not flagged",
      not is_resistant_strain("ATCC 25923", "Staphylococcus aureus ATCC 25923"))

# ── TC08: ≤ operator → Unranked (not in EXACT_OPS) ───────────────────────────
print("\nTC08: '≤' operator → Unranked (only '=' is exact)")
_mic08 = pd.DataFrame([{
    "peptide_id": "dramp_B", "source": "dramp",
    "organism_species": "Escherichia coli",
    "organism_text": "Escherichia coli",
    "mic_operator": "≤", "mic_ug_per_ml": 0.5, "mic_value": 0.5,
    "strain_note": "", "conversion_note": "", "parse_status": "parsed",
}])
result08 = score_pathogen("Escherichia coli", _mic08, _MOL_DF)
check("≤ operator → Unranked", result08.iloc[0]["tier"] == "Unranked",
      result08.iloc[0]["tier"])
check("'=' not in EXACT_OPS? No – '=' IS in EXACT_OPS",
      "=" in EXACT_OPS)
check("'≤' not in EXACT_OPS", "≤" not in EXACT_OPS)

# ── TC09: rank ordering A < B < C < Unranked ─────────────────────────────────
print("\nTC09: tier ordering A < B < C < Unranked within pathogen")
_mic09 = pd.DataFrame([
    {"peptide_id": "dramp_A", "source": "dramp",
     "organism_species": "Escherichia coli",
     "organism_text": "Escherichia coli MRSA", "mic_operator": "=",
     "mic_ug_per_ml": 2.0, "mic_value": 2.0, "strain_note": "MRSA",
     "conversion_note": "", "parse_status": "parsed"},
    {"peptide_id": "dramp_B", "source": "dramp",
     "organism_species": "Escherichia coli",
     "organism_text": "Escherichia coli", "mic_operator": "=",
     "mic_ug_per_ml": 4.0, "mic_value": 4.0, "strain_note": "",
     "conversion_note": "", "parse_status": "parsed"},
    {"peptide_id": "dramp_C", "source": "dramp",
     "organism_species": "Escherichia coli",
     "organism_text": "Escherichia coli", "mic_operator": "=",
     "mic_ug_per_ml": 16.0, "mic_value": 16.0, "strain_note": "",
     "conversion_note": "", "parse_status": "parsed"},
    {"peptide_id": "dramp_D", "source": "dramp",
     "organism_species": "Escherichia coli",
     "organism_text": "Escherichia coli", "mic_operator": ">",
     "mic_ug_per_ml": 64.0, "mic_value": 64.0, "strain_note": "",
     "conversion_note": "", "parse_status": "parsed"},
])
result09 = score_pathogen("Escherichia coli", _mic09, _MOL_DF)
tiers09 = list(result09["tier"])
check("4 rows", len(result09) == 4)
check("first tier A", tiers09[0] == "A", tiers09[0])
check("second tier B", tiers09[1] == "B", tiers09[1])
check("third tier C", tiers09[2] == "C", tiers09[2])
check("fourth Unranked", tiers09[3] == "Unranked", tiers09[3])
check("rank column 1..4", list(result09["rank"]) == [1, 2, 3, 4])

# ── TC10: no matching rows → empty DataFrame ──────────────────────────────────
print("\nTC10: no rows for pathogen → empty result")
result10 = score_pathogen("Neisseria gonorrhoeae", _mic01, _MOL_DF)
check("empty DataFrame for unmatched pathogen", result10.empty)

# ── Summary ───────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*55}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED")
    sys.exit(1)
else:
    print("All tests passed.")

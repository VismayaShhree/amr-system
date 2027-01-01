#!/usr/bin/env python3
"""Tests for score.py.  Run:  python test_score.py"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
from score import (
    MIC_CUTOFF,
    SI_SELECTIVE,
    HEMOLYSIS_LOW_PCT,
    EXACT_OPS,
    is_resistant_strain,
    score_pathogen,
    classify_safety,
    compute_si,
    _get_hc50,
    _get_pct_points,
    _pct_from_cell,
)

PASS = 0
FAIL = 0


def check(name: str, condition: bool, detail: str = "") -> None:
    global PASS, FAIL
    if condition:
        PASS += 1
    else:
        FAIL += 1
    ok = "PASS" if condition else "FAIL"
    print(f"  [{ok}] {name}" + (f": {detail}" if detail else ""))


def almost(a, b, tol=1e-3):
    if a is None:
        return False
    return abs(a - b) / max(abs(b), 1e-10) < tol


# ── Shared mock molecules table ───────────────────────────────────────────────
_MOL_DF = pd.DataFrame([
    {"id": "dramp_A", "source": "dramp", "sequence": "ACDEFGHIKLM", "length": 11, "mol_type": "peptide"},
    {"id": "apd_A",   "source": "apd",   "sequence": "ACDEFGHIKLM", "length": 11, "mol_type": "peptide"},
    {"id": "dramp_B", "source": "dramp", "sequence": "WKWKWKWK",   "length":  8, "mol_type": "peptide"},
    {"id": "dramp_C", "source": "dramp", "sequence": "RRLLRRLL",   "length":  8, "mol_type": "peptide"},
    {"id": "dramp_D", "source": "dramp", "sequence": "GLLDLLKK",   "length":  8, "mol_type": "peptide"},
])

def _hemo_row(pid, measure, value_ug_ml, op="=", species="human", pct_text=""):
    """Build one hemolysis DataFrame row."""
    return {
        "peptide_id": pid, "assay_type": "hemolysis", "measure": measure,
        "value": value_ug_ml, "operator": op, "value_ug_per_ml": value_ug_ml,
        "species": species, "parse_status": "parsed",
        "cell_text": pct_text, "raw_text": f"{measure}={value_ug_ml} µg/mL",
    }

def _cyto_row(pid, value_ug_ml, cell="HeLa"):
    return {
        "peptide_id": pid, "assay_type": "cytotoxicity", "measure": "IC50",
        "value": value_ug_ml, "operator": "=", "value_ug_per_ml": value_ug_ml,
        "species": "", "parse_status": "parsed",
        "cell_text": cell, "raw_text": f"IC50={value_ug_ml} µg/mL",
    }

_EMPTY_HEMO = pd.DataFrame(columns=["peptide_id","assay_type","measure","value",
                                      "operator","value_ug_per_ml","species",
                                      "parse_status","cell_text","raw_text"])
_EMPTY_CYTO = _EMPTY_HEMO.copy()

# ── Original potency-tier tests (updated for new signature) ──────────────────
def _make_mic_df(pid, organism, operator, ug_ml, strain_note=""):
    return pd.DataFrame([{
        "peptide_id": pid, "source": "dramp",
        "organism_species": organism,
        "organism_text": organism + " ATCC 25922",
        "mic_operator": operator, "mic_ug_per_ml": ug_ml, "mic_value": ug_ml,
        "strain_note": strain_note, "conversion_note": "", "parse_status": "parsed",
    }])

print("\nTC01: same-sequence merge – dramp_A and apd_A share sequence")
_mic01 = _make_mic_df("dramp_A", "Escherichia coli", "=", 4.0)
result01 = score_pathogen("Escherichia coli", _mic01, _MOL_DF, _EMPTY_HEMO, _EMPTY_CYTO)
check("one record (merged by sequence)", len(result01) == 1)
r01 = result01.iloc[0]
check("dramp_A in peptide_ids", "dramp_A" in r01["peptide_ids"])
check("apd_A in peptide_ids", "apd_A" in r01["peptide_ids"])
check("sources contains apd", "apd" in r01["sources"])
check("tier B (<=cutoff, not resistant)", r01["tier"] == "B")
check("safety_class No data (no tox rows)", r01["safety_class"] == "No data")

print("\nTC02: operator-only '>' MIC → Unranked")
_mic02 = _make_mic_df("dramp_B", "Escherichia coli", ">", 64.0)
result02 = score_pathogen("Escherichia coli", _mic02, _MOL_DF, _EMPTY_HEMO, _EMPTY_CYTO)
check("tier Unranked", result02.iloc[0]["tier"] == "Unranked")

print("\nTC03: resistant strain → tier A")
_mic03 = _make_mic_df("dramp_C", "Acinetobacter baumannii", "=", 2.0, strain_note="MDR")
result03 = score_pathogen("Acinetobacter baumannii", _mic03, _MOL_DF, _EMPTY_HEMO, _EMPTY_CYTO)
check("tier A (resistant + MIC <= cutoff)", result03.iloc[0]["tier"] == "A")

print("\nTC04: MIC > cutoff → tier C")
_mic04 = _make_mic_df("dramp_D", "Klebsiella pneumoniae", "=", MIC_CUTOFF + 0.001)
result04 = score_pathogen("Klebsiella pneumoniae", _mic04, _MOL_DF, _EMPTY_HEMO, _EMPTY_CYTO)
check("tier C", result04.iloc[0]["tier"] == "C")

print("\nTC05: MIC == cutoff → tier B")
_mic05 = _make_mic_df("dramp_D", "Klebsiella pneumoniae", "=", MIC_CUTOFF)
result05 = score_pathogen("Klebsiella pneumoniae", _mic05, _MOL_DF, _EMPTY_HEMO, _EMPTY_CYTO)
check("tier B at exactly MIC_CUTOFF", result05.iloc[0]["tier"] == "B")

# ── Safety class tests ────────────────────────────────────────────────────────
print(f"\nTC06: HC50 exact → SI={SI_SELECTIVE} → Selective")
sc = classify_safety(4.0, 40.0, "=", [], True)
check(f"SI={SI_SELECTIVE} → Selective (40/4=10)", sc == "Selective", sc)
si, sop = compute_si(40.0, "=", 4.0)
check("SI value 10.0", almost(si, 10.0))
check("SI operator =", sop == "=")

print(f"\nTC07: '>' HC50 gives lower-bound SI → Selective")
sc7 = classify_safety(4.0, 40.0, ">", [], True)
check("lower-bound HC50=40 / MIC=4 → Selective", sc7 == "Selective", sc7)
si7, sop7 = compute_si(40.0, ">", 4.0)
check("SI operator '>'", sop7 == ">")
check("SI value 10.0", almost(si7, 10.0))

print("\nTC08: points only → Probable (no HC50, low lysis at >= MIC)")
# 5% hemolysis at conc=8, MIC=4: 8 >= 4 and 5 <= HEMOLYSIS_LOW_PCT=10
sc8 = classify_safety(4.0, None, "", [(5.0, 8.0, "=")], True)
check("5% at conc >= MIC → Probable", sc8 == "Probable", sc8)

print("\nTC09: HC50 <= MIC → Hemolytic")
sc9 = classify_safety(4.0, 2.0, "=", [], True)
check("HC50=2 < MIC=4 → Hemolytic", sc9 == "Hemolytic", sc9)

print("\nTC10: any point >= 50% at conc <= MIC → Hemolytic")
# 60% hemolysis at conc=3 <= MIC=4
sc10 = classify_safety(4.0, None, "", [(60.0, 3.0, "=")], True)
check("60% at conc=3 <= MIC=4 → Hemolytic", sc10 == "Hemolytic", sc10)

print("\nTC11: no tox rows → No data")
sc11 = classify_safety(4.0, None, "", [], False)
check("no data → No data", sc11 == "No data", sc11)

print("\nTC12: HC50 between MIC and SI_SELECTIVE*MIC → Unclear")
# HC50=20, MIC=4: SI=5, between 1 and 10 → Unclear
sc12 = classify_safety(4.0, 20.0, "=", [], True)
check("HC50/MIC=5, between 1 and SI_SELECTIVE → Unclear", sc12 == "Unclear", sc12)

print("\nTC13: human HC50 preferred over sheep")
_hemo13 = pd.DataFrame([
    _hemo_row("dramp_A", "HC50", 50.0, "=", "human"),   # human HC50=50
    _hemo_row("dramp_A", "HC50", 20.0, "=", "sheep"),   # sheep HC50=20 (lower)
])
hc50_13, op_13, sp_13, flag_13 = _get_hc50(["dramp_A"], _hemo13)
check("uses human HC50=50, not sheep=20", almost(hc50_13, 50.0), str(hc50_13))
check("species = human", sp_13 == "human", sp_13)
check("species_flag False (human used)", not flag_13)

print("\nTC14: fall back to non-human with species_flag")
_hemo14 = pd.DataFrame([
    _hemo_row("dramp_A", "HC50", 30.0, "=", "rat"),
])
hc50_14, op_14, sp_14, flag_14 = _get_hc50(["dramp_A"], _hemo14)
check("uses rat HC50=30", almost(hc50_14, 30.0))
check("species_flag True", flag_14)

print("\nTC15: pct points extracted from cell_text")
_hemo15 = pd.DataFrame([{
    "peptide_id": "dramp_A", "assay_type": "hemolysis",
    "measure": "percent_hemolysis_at_conc",
    "value": 8.0, "operator": "=", "value_ug_per_ml": 8.0,
    "species": "human", "parse_status": "parsed",
    "cell_text": "5.0% hemolysis; against human red blood cells",
    "raw_text": "5% hemolysis at 8 µg/mL",
}])
pts15 = _get_pct_points(["dramp_A"], _hemo15)
check("one point extracted", len(pts15) == 1)
check("pct=5.0, conc=8.0", pts15[0][0] == 5.0 and pts15[0][1] == 8.0)

print("\nTC16: shortlist flag set only for A/B Selective/Probable")
_mic16 = pd.DataFrame([
    {"peptide_id": "dramp_A", "source": "dramp",
     "organism_species": "Salmonella enterica",
     "organism_text": "Salmonella enterica", "mic_operator": "=",
     "mic_ug_per_ml": 2.0, "mic_value": 2.0, "strain_note": "",
     "conversion_note": "", "parse_status": "parsed"},
])
_hemo16 = pd.DataFrame([_hemo_row("dramp_A", "HC50", 80.0, "=", "human")])
result16 = score_pathogen("Salmonella enterica", _mic16, _MOL_DF,
                           _hemo16, _EMPTY_CYTO)
r16 = result16.iloc[0]
check("tier B", r16["tier"] == "B")
check("safety_class Selective (HC50=80/MIC=2=40 >= 10)", r16["safety_class"] == "Selective",
      r16["safety_class"])
check("shortlist True", r16["shortlist"])

print("\nTC17: Hemolytic → NOT in shortlist")
_hemo17 = pd.DataFrame([_hemo_row("dramp_A", "HC50", 1.0, "=", "human")])
result17 = score_pathogen("Salmonella enterica", _mic16, _MOL_DF,
                           _hemo17, _EMPTY_CYTO)
r17 = result17.iloc[0]
check("safety_class Hemolytic (HC50=1 < MIC=2)", r17["safety_class"] == "Hemolytic",
      r17["safety_class"])
check("shortlist False", not r17["shortlist"])

# ── TC18: 32% at 10× MIC → "Unclear (data, not low)" ────────────────────────
print("\nTC18: 32% at 10× MIC, no HC50 → Unclear (data, not low)")
# 32% > HEMOLYSIS_LOW_PCT (10%) → not Probable; 32% < 50% → not Hemolytic; no HC50
sc18 = classify_safety(4.0, None, "", [(32.0, 40.0, "=")], True)
check("32% at 10× MIC → Unclear (data, not low)", sc18 == "Unclear (data, not low)", sc18)

# ── TC19: no tox rows → "No data" ────────────────────────────────────────────
print("\nTC19: no tox rows (has_hemo_data=False) → No data")
sc19 = classify_safety(4.0, None, "", [], False)
check("has_hemo_data=False → No data", sc19 == "No data", sc19)

# ── TC20: percent range "20.6-32%" → upper end 32 used ───────────────────────
print("\nTC20: _pct_from_cell range '20.6-32.0% hemolysis' → uses 32.0 (upper end)")
result20 = _pct_from_cell("20.6-32.0% hemolysis; against human red blood cells")
check("range returns a result", result20 is not None)
check("upper end 32.0 used (conservative)", result20 is not None and abs(result20[1] - 32.0) < 1e-6,
      str(result20))

# Also confirm via _get_pct_points: a row with range cell_text classified conservatively
_hemo20 = pd.DataFrame([{
    "peptide_id": "dramp_A", "assay_type": "hemolysis",
    "measure": "percent_hemolysis_at_conc",
    "value": 64.0, "operator": "=", "value_ug_per_ml": 64.0,
    "species": "human", "parse_status": "parsed",
    "cell_text": "20.6-32.0% hemolysis; RBC",
    "raw_text": "20.6-32% hemolysis at 64 uM",
}])
pts20 = _get_pct_points(["dramp_A"], _hemo20)
check("one pct point extracted", len(pts20) == 1)
check("pct is 32.0 (upper end, not 20.6)", pts20[0][0] == 32.0, str(pts20[0]))
# 32% > HEMOLYSIS_LOW_PCT → would not trigger Probable (conservative)
sc20 = classify_safety(4.0, None, "", [(pts20[0][0], pts20[0][1], pts20[0][2])], True)
check("32% at 64 µg/mL / MIC=4 → Unclear (data, not low) not Probable",
      sc20 == "Unclear (data, not low)", sc20)

# ── Summary ───────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*55}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED")
    sys.exit(1)
else:
    print("All tests passed.")

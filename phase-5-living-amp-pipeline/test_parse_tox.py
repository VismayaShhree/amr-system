#!/usr/bin/env python3
"""Tests for parse_tox.py.  Run:  python test_parse_tox.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from parse_tox import (
    _parse_field,
    _interpolate_hc50,
    estimate_mw,
    convert_to_ug_per_ml,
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
    if a is None or (isinstance(a, float) and math.isnan(a)):
        return False
    return abs(a - b) / max(abs(b), 1e-10) < tol


SEQ = "ACDEFGHIKLMNPQRSTVWY"     # 20-aa test sequence
MW = estimate_mw(SEQ)

# ── TC01: HC50 in µM with MW conversion ─────────────────────────────────────
print("\nTC01: HC50 in µM → MW conversion")
rows = _parse_field("[Ref.99] HC50 = 25 µM against human red blood cells",
                    "hemolysis", MW)
check("one measure row", sum(1 for r in rows if r["measure"] == "HC50") == 1)
r1 = next(r for r in rows if r["measure"] == "HC50")
check("value 25.0", r1["value"] == 25.0)
check("value_ug_per_ml = 25 × MW / 1000", almost(r1["value_ug_per_ml"], 25.0 * MW / 1000))
check("MW note", "MW estimated" in r1["conversion_note"])
check("species human", r1["species"] == "human")

# ── TC02: ± value – mean taken, error discarded ─────────────────────────────
print("\nTC02: HC50 = 25.5 ± 0.3 µM → take 25.5, discard ±0.3")
rows2 = _parse_field("HC50 = 25.5 ± 0.3 µM against human erythrocytes",
                     "hemolysis", MW)
hc_rows2 = [r for r in rows2 if r["measure"] == "HC50"]
check("one HC50 row", len(hc_rows2) == 1)
check("value is 25.5 (not 0.3 or NaN)", hc_rows2[0]["value"] == 25.5)
check("ug/mL computed", hc_rows2[0]["value_ug_per_ml"] is not None)

# ── TC03: CC50 treated as cytotoxicity measure ───────────────────────────────
print("\nTC03: CC50 (cytotoxicity) captured")
rows3 = _parse_field("CC50 = 51.0 ± 4.6 μM against HeLa cells",
                     "cytotoxicity", MW)
cc50_rows = [r for r in rows3 if r["measure"] == "CC50"]
check("CC50 row found", len(cc50_rows) >= 1)
check("value 51.0", cc50_rows[0]["value"] == 51.0)
check("assay_type cytotoxicity", cc50_rows[0]["assay_type"] == "cytotoxicity")

# ── TC04: cell-line prefix "HEK293: IC50=..." ────────────────────────────────
print("\nTC04: cell-line prefix extracted into cell_text")
rows4 = _parse_field("PBMC: IC50 ≥ 65 µM", "cytotoxicity", MW)
ic_rows4 = [r for r in rows4 if r["measure"] == "IC50"]
check("IC50 row found", len(ic_rows4) >= 1)
check("cell_text contains PBMC", "PBMC" in ic_rows4[0]["cell_text"])

# ── TC05: "<10% Hemolysis=40 uM" with pct operator ──────────────────────────
print("\nTC05: <10% Hemolysis=40 uM → pct operator '<', conc=40, percent_hemolysis_at_conc")
rows5 = _parse_field("<10% Hemolysis=40 uM", "hemolysis", MW)
pct_rows5 = [r for r in rows5 if r["measure"] == "percent_hemolysis_at_conc"]
check("percent_hemolysis_at_conc found", len(pct_rows5) >= 1)
check("value 40.0 (concentration)", pct_rows5[0]["value"] == 40.0)
check("cell_text contains '<10'", "<10" in pct_rows5[0]["cell_text"] or "10" in pct_rows5[0]["cell_text"])
check("ug/mL converted via MW", pct_rows5[0]["value_ug_per_ml"] is not None)

# ── TC06: multi-point → interpolation ────────────────────────────────────────
print("\nTC06: multi-point hemolysis → HC50_summary interpolated")
text6 = ("10% hemolysis at 128 µM against mouse erythrocytes, "
         "50% hemolysis at 256 µM against mouse erythrocytes")
rows6 = _parse_field(text6, "hemolysis", MW)
summ6 = [r for r in rows6 if r["measure"] == "HC50_summary"]
pct6  = [r for r in rows6 if r["measure"] == "percent_hemolysis_at_conc"]
check("two percent_hemolysis_at_conc rows", len(pct6) == 2)
check("HC50_summary row present", len(summ6) == 1)
check("operator '=' (interpolated)", summ6[0]["operator"] == "=")
check("hc50_interpolated_ug_ml set", summ6[0]["hc50_interpolated_ug_ml"] is not None)
# HC50 should be between conc1 and conc2 (in ug/mL)
c1 = 128.0 * MW / 1000
c2 = 256.0 * MW / 1000
hc50_val = summ6[0]["hc50_interpolated_ug_ml"]
check("HC50 between 128 µM and 256 µM (ug/mL)", c1 <= hc50_val <= c2, str(hc50_val))
check("point_index 0 on first pct row", pct6[0]["point_index"] == 0)
check("point_index 1 on second pct row", pct6[1]["point_index"] == 1)
check("species mouse", summ6[0]["species"] == "mouse")

# ── TC07: all points above 50% → operator "<" (upper bound) ─────────────────
print("\nTC07: all points ≥50% → operator '<' at lowest conc")
pts_above = [(55.0, 100.0), (70.0, 200.0)]  # all above 50%
hc50_v, hc50_op = _interpolate_hc50(pts_above)
check("operator '<'", hc50_op == "<")
check("hc50 = 100.0 (lowest tested)", almost(hc50_v, 100.0))

# ── TC08: no point reaching 50% → operator ">" (lower bound) ────────────────
print("\nTC08: no point reaches 50% → operator '>' at highest conc")
pts_below = [(5.0, 100.0), (12.0, 200.0), (30.0, 400.0)]
hc50_v2, hc50_op2 = _interpolate_hc50(pts_below)
check("operator '>'", hc50_op2 == ">")
check("hc50 = 400.0 (highest tested)", almost(hc50_v2, 400.0))

# ── TC09: log-linear interpolation sanity ────────────────────────────────────
print("\nTC09: log-linear interpolation – bracketing 0% and 100%")
pts_bracket = [(0.0, 10.0), (100.0, 100.0)]
hc50_v3, hc50_op3 = _interpolate_hc50(pts_bracket)
check("operator '='", hc50_op3 == "=")
# log-linear: log(HC50) = log(10) + (50-0)/(100-0) * (log(100)-log(10))
expected = math.exp(math.log(10) + 0.5 * (math.log(100) - math.log(10)))
check("HC50 = geometric mean of 10 and 100 = ~31.6",
      almost(hc50_v3, expected, tol=0.01), str(hc50_v3))

# ── TC10: max_conc_below_10pct set correctly ─────────────────────────────────
print("\nTC10: max_conc_below_10pct_ug_ml computed")
text10 = ("5% hemolysis at 100 µg/mL against human erythrocytes; "
          "50% hemolysis at 400 µg/mL against human erythrocytes; "
          "80% hemolysis at 800 µg/mL against human erythrocytes")
rows10 = _parse_field(text10, "hemolysis", None)
summ10 = [r for r in rows10 if r["measure"] == "HC50_summary"]
check("HC50_summary present", len(summ10) == 1)
check("max_conc_below_10pct = 100.0 ug/mL",
      almost(summ10[0]["max_conc_below_10pct_ug_ml"], 100.0),
      str(summ10[0]["max_conc_below_10pct_ug_ml"]))

# ── TC11: single point only → no HC50_summary (need ≥2 points) ──────────────
print("\nTC11: single pct point → no HC50_summary")
rows11 = _parse_field("5% hemolysis at 100 µg/mL", "hemolysis", None)
summ11 = [r for r in rows11 if r["measure"] == "HC50_summary"]
check("no HC50_summary from single point", len(summ11) == 0)

# ── TC12: umol/L treated as uM ──────────────────────────────────────────────
print("\nTC12: umol/L → uM (molar conversion)")
rows12 = _parse_field("MHC=1.03 µmol/L against human erythrocytes",
                      "hemolysis", MW)
mhc12 = [r for r in rows12 if r["measure"] == "MHC"]
check("MHC row found", len(mhc12) >= 1)
check("value_ug_per_ml = 1.03 × MW / 1000",
      almost(mhc12[0]["value_ug_per_ml"], 1.03 * MW / 1000))

# ── TC13: no-toxicity-up-to → operator ">" ──────────────────────────────────
print("\nTC13: no hemolytic activity up to 200 µg/mL → no_toxicity_up_to with '>'")
rows13 = _parse_field(
    "It exhibits no hemolytic activity up to a concentration of 200 μg/ml against rat erythrocytes.",
    "hemolysis", MW
)
nup13 = [r for r in rows13 if r["measure"] == "no_toxicity_up_to"]
check("no_toxicity_up_to found", len(nup13) >= 1)
check("operator >", nup13[0]["operator"] == ">")
check("species rat", nup13[0]["species"] == "rat")

# ── TC14: boilerplate → no_information row (not empty) ──────────────────────
print("\nTC14: boilerplate → parse_status no_information (kept, not dropped)")
rows14 = _parse_field(
    "No hemolysis information or data found in the reference(s) presented in this entry",
    "hemolysis", MW
)
check("one no_information row", len(rows14) == 1)
check("parse_status no_information", rows14[0]["parse_status"] == "no_information")

# ── TC15: mg/mL → ×1000 ─────────────────────────────────────────────────────
print("\nTC15: IC50 in mg/mL → ×1000 to µg/mL")
rows15 = _parse_field("IC50 = 1.5 mg/ml against HeLa cells", "cytotoxicity", None)
ic15 = [r for r in rows15 if r["measure"] == "IC50"]
check("IC50 found", len(ic15) >= 1)
check("value_ug_per_ml = 1500", almost(ic15[0]["value_ug_per_ml"], 1500.0))

# ── TC16: species for sheep RBC ──────────────────────────────────────────────
print("\nTC16: sheep RBC → species 'sheep'")
rows16 = _parse_field("[Ref.99] No hemolytic activity up to 500 µg/mL against sheep blood.",
                      "hemolysis", None)
species_vals = [r["species"] for r in rows16 if r.get("species")]
check("species sheep found", "sheep" in species_vals)

# ── TC17: cytotoxicity rows have empty species ───────────────────────────────
print("\nTC17: cytotoxicity rows have empty species (not RBC)")
rows17 = _parse_field("IC50 = 10 µg/mL against HeLa cells", "cytotoxicity", None)
ic17 = [r for r in rows17 if r["measure"] == "IC50"]
check("species is empty for cytotoxicity", ic17[0]["species"] == "")

# ── TC18: estimate_mw and convert basic sanity ───────────────────────────────
print("\nTC18: estimate_mw and convert_to_ug_per_ml basics")
check("AAAA MW ≈ 302.33", almost(estimate_mw("AAAA"), 302.33, tol=0.01))
check("None seq → None", estimate_mw(None) is None)
ug_mg, _, _ = convert_to_ug_per_ml(5.0, "mg/L", None)
check("5 mg/L = 5 µg/mL", almost(ug_mg, 5.0))

# ── TC19: mean value taken from "N ± err% hemolysis at CONC UNIT" ─────────
print("\nTC19: 32 ± 7% hemolytic activity at 50 ug/ml → mean 32%, not error 7%")
rows19 = _parse_field(
    "[Ref.19716842]32 ± 7% hemolytic activity at 50 ug/ml against human red blood cells",
    "hemolysis", MW)
pct19 = [r for r in rows19 if r["measure"] == "percent_hemolysis_at_conc"]
check("percent_hemolysis_at_conc found", len(pct19) >= 1)
check("concentration value 50.0", pct19[0]["value"] == 50.0)
check("cell_text starts with '32'", pct19[0]["cell_text"].startswith("32"), pct19[0]["cell_text"])
check("species human", pct19[0]["species"] == "human")
check("value_ug_per_ml 50.0 (ug/ml = 1:1)", abs(pct19[0]["value_ug_per_ml"] - 50.0) < 1e-3)

# ── TC20: mean value taken from "N ± err% Hemolysis=CONC UNIT" ─────────────
print("\nTC20: 47 ± 7.2% Hemolysis=375 uM → mean 47%, not error 7.2%")
rows20 = _parse_field("47 ± 7.2% Hemolysis=375 uM", "hemolysis", MW)
# 47% is not 50, so should give percent_hemolysis_at_conc (not HC50 directly)
pct20 = [r for r in rows20 if r["measure"] == "percent_hemolysis_at_conc"]
check("percent_hemolysis_at_conc found", len(pct20) >= 1)
check("cell_text starts with '47'", pct20[0]["cell_text"].startswith("47"), pct20[0]["cell_text"])
check("concentration 375 uM converted via MW", pct20[0]["value_ug_per_ml"] is not None)
check("value_ug_per_ml = 375 × MW / 1000",
      abs(pct20[0]["value_ug_per_ml"] - 375.0 * MW / 1000) < 1.0, str(pct20[0]["value_ug_per_ml"]))

# ── Summary ──────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*55}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED")
    sys.exit(1)
else:
    print("All tests passed.")

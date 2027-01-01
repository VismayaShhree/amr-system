#!/usr/bin/env python3
"""Tests for parse_tox.py.  Run:  python test_parse_tox.py"""
from __future__ import annotations

import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
from parse_tox import (
    _parse_field,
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

# ── TC01: HC50 in µM → converted with MW ─────────────────────────────────────
print("\nTC01: HC50 in µM → MW conversion (hemolysis)")
mw = estimate_mw(SEQ)
rows = _parse_field(
    "[Ref.12345] HC50 = 25 µM against human red blood cells",
    "hemolysis", mw
)
check("one row returned", len(rows) == 1)
r = rows[0]
check("assay_type hemolysis", r["assay_type"] == "hemolysis")
check("measure HC50", r["measure"] == "HC50")
check("value 25.0", r["value"] == 25.0)
check("operator =", r["operator"] == "=")
check("unit_raw µM", "M" in r["unit_raw"])
check("value_ug_per_ml = 25 × MW / 1000",
      almost(r["value_ug_per_ml"], 25.0 * mw / 1000.0))
check("conversion note mentions MW", "MW estimated" in r["conversion_note"])
check("parse_status parsed", r["parse_status"] == "parsed")
check("cell_text mentions RBC or erythro",
      any(w in r["cell_text"].lower() for w in ("rbc", "red blood", "erythro")))

# ── TC02: HD50 in µg/mL → direct conversion ──────────────────────────────────
print("\nTC02: HD50 in µg/mL → direct (no MW needed)")
rows2 = _parse_field(
    "HD50 = 11.6 μg/mL against human red blood cells",
    "hemolysis", None   # no MW available — should still work for mass/volume
)
check("one row", len(rows2) == 1)
check("measure HD50", rows2[0]["measure"] == "HD50")
check("value_ug_per_ml 11.6", almost(rows2[0]["value_ug_per_ml"], 11.6))
check("no MW note", "MW" not in rows2[0]["conversion_note"])

# ── TC03: percent hemolysis at concentration ──────────────────────────────────
print("\nTC03: percent hemolysis at concentration")
rows3 = _parse_field(
    "[Ref.25100358] Crotalicidin reached 10% hemolysis at 25 μM.",
    "hemolysis", mw
)
check("at least one row", len(rows3) >= 1)
pct_rows = [r for r in rows3 if r["measure"] == "percent_hemolysis_at_conc"]
check("measure percent_hemolysis_at_conc found", len(pct_rows) >= 1)
pr = pct_rows[0]
check("value 25.0 (the concentration)", pr["value"] == 25.0)
check("value_ug_per_ml = 25 × MW / 1000 (conc. converted)",
      almost(pr["value_ug_per_ml"], 25.0 * mw / 1000.0))
check("cell_text contains '10%'", "10%" in pr["cell_text"] or "10" in pr["cell_text"])

# ── TC04: no_toxicity_up_to → operator '>' ───────────────────────────────────
print("\nTC04: no hemolytic activity up to X → no_toxicity_up_to with '>'")
rows4 = _parse_field(
    "It exhibits no hemolytic activity up to a concentration of 200 μg/ml against rat erythrocytes.",
    "hemolysis", mw
)
check("at least one row", len(rows4) >= 1)
nup = [r for r in rows4 if r["measure"] == "no_toxicity_up_to"]
check("no_toxicity_up_to found", len(nup) >= 1)
check("operator >", nup[0]["operator"] == ">")
check("value 200.0", nup[0]["value"] == 200.0)
check("value_ug_per_ml 200.0 (direct, µg/ml)", almost(nup[0]["value_ug_per_ml"], 200.0))

# ── TC05: mg/mL unit → ×1000 conversion ──────────────────────────────────────
print("\nTC05: IC50 in mg/mL → ×1000 to µg/mL")
rows5 = _parse_field(
    "IC50 = 1.5 mg/ml against HeLa cells",
    "cytotoxicity", None
)
check("one row", len(rows5) == 1)
check("measure IC50", rows5[0]["measure"] == "IC50")
check("value_ug_per_ml = 1500", almost(rows5[0]["value_ug_per_ml"], 1500.0))
check("assay_type cytotoxicity", rows5[0]["assay_type"] == "cytotoxicity")

# ── TC06: µM without sequence → no_sequence ──────────────────────────────────
print("\nTC06: molar unit without sequence → no_sequence status")
rows6 = _parse_field(
    "HC50 = 50 µM against human erythrocytes",
    "hemolysis", None   # no MW
)
check("one row", len(rows6) == 1)
check("parse_status no_sequence", rows6[0]["parse_status"] == "no_sequence")
check("value_ug_per_ml None", rows6[0]["value_ug_per_ml"] is None)
check("value 50.0 preserved", rows6[0]["value"] == 50.0)

# ── TC07: operator > with molar unit ─────────────────────────────────────────
print("\nTC07: HC50 > 200 µM → operator '>' preserved")
rows7 = _parse_field(
    "[Ref:15544856]HC50>200 μM hemolytic activity",
    "hemolysis", mw
)
check("one row", len(rows7) == 1)
check("operator >", rows7[0]["operator"] == ">")
check("measure HC50", rows7[0]["measure"] == "HC50")
check("value 200.0", rows7[0]["value"] == 200.0)

# ── TC08: MHC pattern ─────────────────────────────────────────────────────────
print("\nTC08: MHC value")
rows8 = _parse_field(
    "[Ref.22518150]MHC=250 µg/mL against human erythrocytes",
    "hemolysis", mw
)
check("one row", len(rows8) == 1)
check("measure MHC", rows8[0]["measure"] == "MHC")
check("value 250", rows8[0]["value"] == 250.0)
check("direct conversion", almost(rows8[0]["value_ug_per_ml"], 250.0))

# ── TC09: cytotoxicity IC50 ──────────────────────────────────────────────────
print("\nTC09: cytotoxicity IC50 in µg/mL")
rows9 = _parse_field(
    "[Ref.7802859] IC50 = 1.3 μg/mL against P388 leukemia cells in vitro.",
    "cytotoxicity", mw
)
check("one row", len(rows9) == 1)
check("assay_type cytotoxicity", rows9[0]["assay_type"] == "cytotoxicity")
check("measure IC50", rows9[0]["measure"] == "IC50")
check("value 1.3", rows9[0]["value"] == 1.3)
check("value_ug_per_ml 1.3", almost(rows9[0]["value_ug_per_ml"], 1.3))

# ── TC10: no_toxicity_up_to for cytotoxicity ─────────────────────────────────
print("\nTC10: not cytotoxic up to X µg/mL")
rows10 = _parse_field(
    "[Ref.34206990]No cytotoxicity on HEK293T cells up to 50 μg/mL.",
    "cytotoxicity", mw
)
check("at least one row", len(rows10) >= 1)
nup10 = [r for r in rows10 if r["measure"] == "no_toxicity_up_to"]
check("no_toxicity_up_to for cytotox", len(nup10) >= 1)
check("operator >", nup10[0]["operator"] == ">")
check("value 50.0", nup10[0]["value"] == 50.0)

# ── TC11: failed parse – qualitative only ─────────────────────────────────────
print("\nTC11: qualitative text without numbers → no useful rows")
rows11 = _parse_field(
    "[Ref.17272268] Non-hemolytic activity against rabbit red blood cells",
    "hemolysis", mw
)
parsed11 = [r for r in rows11 if r["parse_status"] == "parsed"]
check("no parsed rows from qualitative text", len(parsed11) == 0)

# ── TC12: nM unit conversion ─────────────────────────────────────────────────
print("\nTC12: IC50 in nM → converted to µg/mL with MW")
rows12 = _parse_field(
    "CEM-SS cells: IC50=4800 nM",
    "cytotoxicity", mw
)
check("one row", len(rows12) == 1)
check("measure IC50", rows12[0]["measure"] == "IC50")
check("value_ug_per_ml = 4800 × MW / 1e6",
      almost(rows12[0]["value_ug_per_ml"], 4800.0 * mw / 1e6))
check("MW note present", "MW estimated" in rows12[0]["conversion_note"])

# ── TC13: estimate_mw sanity ─────────────────────────────────────────────────
print("\nTC13: estimate_mw")
check("AAAA MW ≈ 302.33", almost(estimate_mw("AAAA"), 302.33, tol=0.01))
check("None → None", estimate_mw(None) is None)

# ── TC14: boilerplate skipped ─────────────────────────────────────────────────
print("\nTC14: boilerplate 'No hemolysis information…' → skipped entirely")
rows14 = _parse_field(
    "No hemolysis information or data found in the reference(s) presented in this entry",
    "hemolysis", mw
)
check("zero rows from boilerplate", len(rows14) == 0)

# ── TC15: mg/L unit → direct 1:1 ─────────────────────────────────────────────
print("\nTC15: HC50 in mg/L → 1:1 (mg/L == µg/mL)")
rows15 = _parse_field(
    "HC50 = 32 mg/L against human erythrocytes",
    "hemolysis", None
)
check("one row", len(rows15) == 1)
check("value_ug_per_ml 32.0", almost(rows15[0]["value_ug_per_ml"], 32.0))
check("parse_status parsed", rows15[0]["parse_status"] == "parsed")

# ── Summary ───────────────────────────────────────────────────────────────────
total = PASS + FAIL
print(f"\n{'='*55}")
print(f"Results: {PASS} passed, {FAIL} failed out of {total} checks")
if FAIL:
    print("SOME TESTS FAILED")
    sys.exit(1)
else:
    print("All tests passed.")

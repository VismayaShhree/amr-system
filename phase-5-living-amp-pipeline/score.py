#!/usr/bin/env python3
"""
Score AMPs against Phase 1 priority pathogens.

Potency tiers (per pathogen, species-level MIC match):
  A = best exact-operator (=) MIC <= MIC_CUTOFF, on a resistant strain
  B = best exact-operator MIC <= MIC_CUTOFF, standard/unknown strain
  C = best exact-operator MIC > MIC_CUTOFF
  Unranked = no exact-operator MIC for this pathogen

Safety classes (from data/peptide_tox.csv hemolysis rows):
  Selective  — SI = HC50 / best_MIC >= SI_SELECTIVE; lower-bound HC50 counts
  Probable   — no HC50 but a point with lysis <= HEMOLYSIS_LOW_PCT at >= best_MIC
  Hemolytic  — HC50 <= best_MIC, or any point >= 50% lysis at <= best_MIC
  Unclear    — HC50 bound between 1× and SI_SELECTIVE× best_MIC
  No data    — no numeric hemolysis data for this peptide

Shortlist = tier A or B AND safety_class Selective or Probable.
Ranked by safety_class (Selective first), SI desc, best_MIC asc.

Outputs: data/peptide_scores.csv, data/report_peptides.md
Usage:   python score.py
"""
from __future__ import annotations

import re
import sqlite3
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DB = HERE / "../phase-1-intelligence-layer/data/amr.db"
MIC_CSV    = HERE / "data/peptide_mic.csv"
TOX_CSV    = HERE / "data/peptide_tox.csv"
SCORES_CSV = HERE / "data/peptide_scores.csv"
REPORT_MD  = HERE / "data/report_peptides.md"

# ── Config ────────────────────────────────────────────────────────────────────
MIC_CUTOFF:        float = 8.0    # µg/mL; tiers A and B require best MIC <= this
SI_SELECTIVE:      float = 10.0   # selectivity index threshold for "Selective"
HEMOLYSIS_LOW_PCT: float = 10.0   # max % lysis at >= best_MIC for "Probable"

# ── Priority pathogens ────────────────────────────────────────────────────────
TARGET_SPECIES: list[str] = [
    "Acinetobacter baumannii",
    "Neisseria gonorrhoeae",
    "Escherichia coli",
    "Salmonella enterica",
    "Klebsiella pneumoniae",
]

PATHOGEN_ALERTS: dict[str, list[tuple]] = {
    "Acinetobacter baumannii": [
        ("Doripenem",                    "Carbapenems",     62.0,  384,     "2019-2020"),
        ("Imipenem",                     "Carbapenems",     58.3,  40_030,  "2018-2020"),
        ("Gentamicin",                   "Aminoglycosides", 57.5,  31_245,  "2018-2020"),
        ("Meropenem",                    "Carbapenems",     56.2,  40_819,  "2018-2020"),
        ("Amikacin",                     "Aminoglycosides", 45.9,  35_002,  "2018-2020"),
    ],
    "Neisseria gonorrhoeae": [
        ("Ciprofloxacin",                "Fluoroquinolones",51.2,  12_188,  "2018-2020"),
    ],
    "Escherichia coli": [
        ("Ampicillin",                   "Penicillins",     48.6, 4_327_811,"2018-2020"),
        ("Levofloxacin",                 "Fluoroquinolones",28.5, 2_018_525,"2018-2020"),
        ("Trimethoprim/sulfamethoxazole","Sulfonamides",    26.4, 2_153_258,"2018-2020"),
    ],
    "Salmonella enterica": [
        ("Ciprofloxacin",                "Fluoroquinolones",28.3,  39_301,  "2018-2020"),
    ],
    "Klebsiella pneumoniae": [
        ("Trimethoprim/sulfamethoxazole","Sulfonamides",    26.4, 367_217, "2018-2020"),
    ],
}

# ── MIC / potency tier ────────────────────────────────────────────────────────
_RESISTANT_RE = re.compile(
    r"\b(?:MRSA|MDR|XDR|PDR|drug[- ]resistant|resistant|ESBL|"
    r"carbapenem[- ]resistant|clinical\s+isolate|VISA|VRSA|"
    r"methicillin[- ]resistant|vancomycin[- ]resistant)\b",
    re.IGNORECASE,
)
EXACT_OPS: frozenset[str] = frozenset({"="})


def is_resistant_strain(strain_note, organism_text) -> bool:
    for t in (strain_note, organism_text):
        if isinstance(t, str) and _RESISTANT_RE.search(t):
            return True
    return False


# ── Toxicity helpers ──────────────────────────────────────────────────────────
_PCT_FROM_CELL_RE = re.compile(
    r"([<>≤≥]?)(\d[\d\.]*)(?:-(\d[\d\.]*))?\s*%\s*(?:h[ae]molysis|lysis|h[ae]molytic)", re.I
)

_HC50_MEASURES = frozenset({"HC50_SUMMARY", "HC50", "HD50", "MHC"})
_OP_BOUNDS = frozenset({">", "≥"})
_OP_UPPER  = frozenset({"<", "≤"})


def _pct_from_cell(cell_text: str) -> tuple[str, float] | None:
    m = _PCT_FROM_CELL_RE.search(str(cell_text))
    if m:
        lo = float(m.group(2))
        # For ranges like "20.6-32%", use upper end (conservative for Hemolytic/Probable checks)
        hi = float(m.group(3)) if m.group(3) else lo
        return (m.group(1) or "="), max(lo, hi)
    return None


def _get_hc50(mol_ids: list[str], hemo_df: pd.DataFrame
              ) -> tuple[float | None, str, str, bool]:
    """
    Return (hc50_ug_ml, operator, species, species_flag).
    Prefers human RBC; falls back to other species (species_flag=True).
    Uses HC50_summary, HC50, HD50, MHC measure rows with parsed status.
    Takes lowest hc50_ug_ml as conservative safety estimate.
    """
    sub = hemo_df[
        hemo_df["peptide_id"].isin(mol_ids) &
        hemo_df["measure"].str.upper().isin(_HC50_MEASURES) &
        (hemo_df["parse_status"] == "parsed") &
        hemo_df["value_ug_per_ml"].notna()
    ].copy()

    if sub.empty:
        return None, "", "", False

    def _best(rows: pd.DataFrame) -> tuple[float | None, str, str]:
        if rows.empty:
            return None, "", ""
        r = rows.sort_values("value_ug_per_ml").iloc[0]
        return r["value_ug_per_ml"], r.get("operator", "="), str(r.get("species", ""))

    human = sub[sub["species"] == "human"]
    val, op, sp = _best(human)
    if val is not None:
        return val, op, sp, False

    val, op, sp = _best(sub)
    return val, op, sp, True


def _get_pct_points(mol_ids: list[str], hemo_df: pd.DataFrame
                    ) -> list[tuple[float, float, str]]:
    """Return [(pct, conc_ug_ml, pct_op)] from percent_hemolysis_at_conc rows."""
    sub = hemo_df[
        hemo_df["peptide_id"].isin(mol_ids) &
        (hemo_df["measure"] == "percent_hemolysis_at_conc") &
        (hemo_df["parse_status"] == "parsed") &
        hemo_df["value_ug_per_ml"].notna()
    ]
    pts = []
    for _, row in sub.iterrows():
        info = _pct_from_cell(row["cell_text"])
        if info:
            pct_op, pct_val = info
            pts.append((pct_val, row["value_ug_per_ml"], pct_op))
    return pts


def _get_cyto_ic50(mol_ids: list[str], cyto_df: pd.DataFrame
                   ) -> tuple[float | None, str]:
    """Return (lowest_ic50_ug_ml, cell_text)."""
    sub = cyto_df[
        cyto_df["peptide_id"].isin(mol_ids) &
        (cyto_df["parse_status"] == "parsed") &
        cyto_df["value_ug_per_ml"].notna()
    ]
    if sub.empty:
        return None, ""
    r = sub.sort_values("value_ug_per_ml").iloc[0]
    return r["value_ug_per_ml"], str(r.get("cell_text", ""))


def classify_safety(
    best_mic: float | None,
    hc50: float | None,
    hc50_op: str,
    pct_points: list[tuple[float, float, str]],
    has_hemo_data: bool,
    sp_flag: bool = False,
    pct_sp_flag: bool = False,
) -> str:
    """
    Returns safety_class string.
    pct_points: list of (pct_value, conc_ug_ml, pct_op).
    sp_flag: True when HC50 comes from non-human / unknown species.
    pct_sp_flag: True when pct_points have no human-RBC data.
    Selective/Probable from non-human RBC yields "Selective (non-human RBC)" /
    "Probable (non-human RBC)"; not included in shortlist.
    """
    if not has_hemo_data or best_mic is None or best_mic <= 0:
        return "No data"

    # Hemolytic: any point >= 50% at conc <= MIC
    for pct_val, conc, pct_op in pct_points:
        if pct_val >= 50 and conc <= best_mic and pct_op not in ("<", "≤"):
            return "Hemolytic"

    # Hemolytic via HC50
    if hc50 is not None:
        if hc50_op in ("=", "", None) or hc50_op in _OP_UPPER:
            if hc50 <= best_mic:
                return "Hemolytic"

    # Selective: lower-bound SI counts
    if hc50 is not None:
        if hc50_op in ("=", "", None) or hc50_op in _OP_BOUNDS:
            si = hc50 / best_mic
            if si >= SI_SELECTIVE:
                return "Selective (non-human RBC)" if sp_flag else "Selective"

    # Probable: no HC50 but point with low lysis at >= MIC
    if hc50 is None:
        for pct_val, conc, pct_op in pct_points:
            if pct_val <= HEMOLYSIS_LOW_PCT and conc >= best_mic:
                return "Probable (non-human RBC)" if pct_sp_flag else "Probable"
        # has_hemo_data=True here (checked at top): data exists but no qualifying point
        return "Unclear (data, not low)"

    # Unclear: HC50 is between 1× and SI_SELECTIVE× MIC (or bound in that range)
    return "Unclear"


def compute_si(hc50: float | None, hc50_op: str, best_mic: float | None
               ) -> tuple[float | None, str]:
    """Return (si_value, si_op). si_op '>' means lower bound."""
    if hc50 is None or best_mic is None or best_mic <= 0:
        return None, ""
    si = round(hc50 / best_mic, 2)
    if hc50_op in _OP_BOUNDS:
        return si, ">"
    if hc50_op in _OP_UPPER:
        return si, "<"
    return si, "="


# ── Scoring ───────────────────────────────────────────────────────────────────
def score_pathogen(
    target: str,
    mic_df: pd.DataFrame,
    mol_df: pd.DataFrame,
    hemo_df: pd.DataFrame,
    cyto_df: pd.DataFrame,
) -> pd.DataFrame:
    rows = mic_df[
        (mic_df["organism_species"] == target) &
        (mic_df["parse_status"].isin(["parsed", "no_sequence"]))
    ].copy()
    if rows.empty:
        return pd.DataFrame()

    mol_id_df = mol_df[["id", "sequence", "length"]].rename(columns={"id": "peptide_id"})
    rows = rows.merge(mol_id_df, on="peptide_id", how="left")
    rows["seq_norm"] = rows["sequence"].str.upper().str.strip().fillna("")

    pep_mol = mol_df[mol_df["mol_type"] == "peptide"].copy()
    pep_mol["seq_norm"] = pep_mol["sequence"].str.upper().str.strip().fillna("")
    seq_index = (
        pep_mol[pep_mol["seq_norm"] != ""]
        .groupby("seq_norm")
        .agg(all_ids=("id", list), all_sources=("source", list))
    )

    records: list[dict] = []
    for seq_norm, grp in rows.groupby("seq_norm"):
        if not seq_norm:
            continue

        exact_rows = grp[grp["mic_operator"].isin(EXACT_OPS) & grp["mic_ug_per_ml"].notna()]
        best_mic = float(exact_rows["mic_ug_per_ml"].min()) if not exact_rows.empty else None
        n_meas = int(grp["mic_ug_per_ml"].notna().sum())
        resistant = bool(
            grp.apply(lambda r: is_resistant_strain(r.get("strain_note"), r.get("organism_text")), axis=1).any()
        )
        mw_est = bool(grp["conversion_note"].str.contains("MW estimated", na=False).any())

        if best_mic is None:
            tier = "Unranked"
        elif best_mic <= MIC_CUTOFF and resistant:
            tier = "A"
        elif best_mic <= MIC_CUTOFF:
            tier = "B"
        else:
            tier = "C"

        if seq_norm in seq_index.index:
            all_ids = seq_index.loc[seq_norm, "all_ids"]
            all_sources = sorted(set(seq_index.loc[seq_norm, "all_sources"]))
        else:
            all_ids = list(grp["peptide_id"].unique())
            all_sources = sorted(set(grp["source"].dropna()))

        # ── toxicity / safety ─────────────────────────────────────────────
        hc50, hc50_op, hc50_sp, sp_flag = _get_hc50(all_ids, hemo_df)
        pct_pts = _get_pct_points(all_ids, hemo_df)
        has_hemo = not hemo_df[
            hemo_df["peptide_id"].isin(all_ids) &
            (hemo_df["parse_status"] == "parsed")
        ].empty

        # also count no_toxicity_up_to rows as "has data" for Probable/Unclear
        has_hemo = has_hemo or not hemo_df[
            hemo_df["peptide_id"].isin(all_ids) &
            (hemo_df["measure"] == "no_toxicity_up_to") &
            (hemo_df["parse_status"] == "parsed")
        ].empty

        # pct_sp_flag: True if no human-RBC pct_hemolysis data for this peptide
        pct_species_df = hemo_df[
            hemo_df["peptide_id"].isin(all_ids) &
            (hemo_df["measure"] == "percent_hemolysis_at_conc") &
            (hemo_df["parse_status"] == "parsed") &
            hemo_df["value_ug_per_ml"].notna()
        ]
        pct_has_human = (pct_species_df["species"] == "human").any()
        pct_sp_flag = not pct_has_human

        safety = classify_safety(
            best_mic, hc50, hc50_op, pct_pts, has_hemo,
            sp_flag=sp_flag, pct_sp_flag=pct_sp_flag,
        )
        si_val, si_op = compute_si(hc50, hc50_op, best_mic)
        cyto_ic50, cyto_cell = _get_cyto_ic50(all_ids, cyto_df)

        # raw hemolysis text (first HC50 row's raw_text, for reporting)
        hemo_sub = hemo_df[hemo_df["peptide_id"].isin(all_ids) &
                            hemo_df["measure"].str.upper().isin(_HC50_MEASURES) &
                            (hemo_df["parse_status"] == "parsed")]
        hemo_raw = hemo_sub["raw_text"].iloc[0][:120] if not hemo_sub.empty else ""

        # hc50_source: "MHC" when the winning HC50 row is an MHC measure
        hc50_source = ""
        if hc50 is not None and not hemo_sub.empty:
            h_human = hemo_sub[hemo_sub["species"] == "human"]
            h_win = h_human if not h_human.empty else hemo_sub
            m_used = h_win.sort_values("value_ug_per_ml").iloc[0]["measure"].upper()
            if m_used == "MHC":
                hc50_source = "MHC"

        records.append({
            "pathogen":               target,
            "tier":                   tier,
            "peptide_ids":            "; ".join(str(i) for i in all_ids),
            "sequence":               seq_norm,
            "length":                 len(seq_norm),
            "best_mic_ug_ml":         round(best_mic, 4) if best_mic is not None else None,
            "n_measurements":         n_meas,
            "resistant_strain_flag":  resistant,
            "mw_estimated_flag":      mw_est,
            "sources":                "; ".join(all_sources),
            "hc50_ug_ml":             round(hc50, 4) if hc50 is not None else None,
            "hc50_operator":          hc50_op,
            "hc50_species":           hc50_sp,
            "species_flag":           sp_flag,
            "hc50_source":            hc50_source,
            "selectivity_index":      si_val,
            "si_operator":            si_op,
            "safety_class":           safety,
            "cytotoxicity_ic50_ug_ml": round(cyto_ic50, 4) if cyto_ic50 is not None else None,
            "cytotoxicity_cell":      cyto_cell,
            "hemo_raw_text":          hemo_raw,
        })

    df = pd.DataFrame(records)
    if df.empty:
        return df

    _TIER_ORD = {"A": 0, "B": 1, "C": 2, "Unranked": 3}
    df["_to"] = df["tier"].map(_TIER_ORD)
    df["_ms"] = df["best_mic_ug_ml"].fillna(1e9)
    df = df.sort_values(["_to", "_ms"]).drop(columns=["_to", "_ms"])
    df = df.reset_index(drop=True)
    df.insert(1, "potency_rank", range(1, len(df) + 1))

    # Shortlist flag (tier A or B, safety Selective or Probable, human RBC only)
    _SAFE_CLASSES = frozenset({"Selective", "Probable"})
    _RANKED_TIERS = frozenset({"A", "B"})
    df["shortlist"] = (
        df["tier"].isin(_RANKED_TIERS) & df["safety_class"].isin(_SAFE_CLASSES)
    )

    # shortlist_rank: 1..n within this pathogen for shortlist rows
    _SC_ORD = {"Selective": 0, "Probable": 1}
    sl_idx = df[df["shortlist"]].copy()
    sl_idx = sl_idx.assign(
        _sc=sl_idx["safety_class"].map(_SC_ORD).fillna(9),
        _si=sl_idx["selectivity_index"].fillna(-1) * -1,
        _mic=sl_idx["best_mic_ug_ml"].fillna(1e9),
    ).sort_values(["_sc", "_si", "_mic"])
    sl_rank = pd.Series(range(1, len(sl_idx) + 1), index=sl_idx.index, dtype="Int64")
    df["shortlist_rank"] = sl_rank

    return df


# ── Report ────────────────────────────────────────────────────────────────────
_SAFETY_ORDER = [
    "Selective", "Probable",
    "Selective (non-human RBC)", "Probable (non-human RBC)",
    "Hemolytic", "Unclear", "Unclear (data, not low)", "No data",
]
_SAFE_CLASSES = frozenset({"Selective", "Probable"})
_NONHUMAN_CLASSES = frozenset({"Selective (non-human RBC)", "Probable (non-human RBC)"})
_RANKED_TIERS = frozenset({"A", "B"})

_MHC_NOTE = (
    "> **Note on MHC:** Rows marked `hc50_source=MHC` use the Minimum Hemolytic "
    "Concentration, which is typically lower than the true HC50 (the concentration "
    "causing 50% lysis). Selectivity index values derived from MHC are therefore "
    "conservative — the true SI is likely higher."
)


def write_report(all_scores: pd.DataFrame) -> str:
    lines = [
        "# Phase 5: AMP Candidate Report",
        "",
        "> **Disclaimer:** MIC values and hemolysis measurements come from different",
        "> laboratories and assay methods and are not strictly comparable across studies.",
        "> Percent-hemolysis interpolation is an estimate; the true HC50 may differ.",
        "> Molar-to-mass conversions (µM → µg/mL) are estimated from MW derived from",
        "> sequence; non-standard residues or modifications will cause errors.",
        "> Species of red blood cells differ between studies; human RBC is preferred",
        "> but not always available. Peptides with **No data** are not shown as safe;",
        "> absence of hemolysis data is not absence of toxicity.",
        "> Selective and Probable classes require human-RBC data. Entries based on",
        "> non-human or unknown-species RBC are listed separately and excluded from",
        "> the shortlist.",
        "",
        _MHC_NOTE,
        "",
    ]

    for target in TARGET_SPECIES:
        s = all_scores[all_scores["pathogen"] == target]
        lines.append(f"## {target}")
        lines.append("")

        # Resistance profile
        lines.append("### Resistance profile (Phase 1, GLASS 2018–2020, ≥25% threshold)")
        lines.append("")
        lines.append("| Antibiotic | Drug class | Resistance | Isolates | Years |")
        lines.append("|------------|------------|------------|----------|-------|")
        for ab, cls, pct, iso, yrs in PATHOGEN_ALERTS.get(target, []):
            lines.append(f"| {ab} | {cls} | {pct}% | {iso:,} | {yrs} |")
        lines.append("")

        # Count table: tier × safety_class (A+B only)
        ab = s[s["tier"].isin(_RANKED_TIERS)]
        lines.append("### Potency × safety count (tiers A and B)")
        lines.append("")
        lines.append(
            "| Tier | Selective | Probable | Sel(non-hRBC) | Prob(non-hRBC) | "
            "Hemolytic | Unclear | Uncl(data) | No data |"
        )
        lines.append(
            "|------|-----------|----------|---------------|----------------|"
            "-----------|---------|------------|---------|"
        )
        for tier in ["A", "B"]:
            t = ab[ab["tier"] == tier]
            tc = t["safety_class"].value_counts()
            lines.append(
                f"| {tier} | {tc.get('Selective',0)} | {tc.get('Probable',0)} | "
                f"{tc.get('Selective (non-human RBC)',0)} | "
                f"{tc.get('Probable (non-human RBC)',0)} | "
                f"{tc.get('Hemolytic',0)} | {tc.get('Unclear',0)} | "
                f"{tc.get('Unclear (data, not low)',0)} | {tc.get('No data',0)} |"
            )
        lines.append("")

        # Shortlist top 20 (human RBC only)
        sl = s[s["shortlist"]].copy()
        sl = sl.sort_values("shortlist_rank")

        lines.append("### Shortlist – top 20 (tier A/B, Selective/Probable, human RBC)")
        lines.append("")
        if sl.empty:
            lines.append("*No shortlist peptides for this pathogen.*")
        else:
            lines.append(
                "| # | Tier | Safety | Best MIC µg/mL | HC50 µg/mL | SI | "
                "MHC? | MW? | Resistant | Seq (20 aa) | Length | Sources |"
            )
            lines.append(
                "|---|------|--------|---------------|------------|-----|"
                "-----|-----|-----------|------------|--------|---------|"
            )
            for _, r in sl.head(20).iterrows():
                mic_s = f"{r['best_mic_ug_ml']:.3f}" if pd.notna(r["best_mic_ug_ml"]) else "—"
                hc_s = (
                    f"{r['hc50_operator']}{r['hc50_ug_ml']:.1f}"
                    if pd.notna(r.get("hc50_ug_ml"))
                    else "—"
                )
                si_s = (
                    f"{r['si_operator']}{r['selectivity_index']:.1f}"
                    if pd.notna(r.get("selectivity_index"))
                    else "—"
                )
                seq_s = (r["sequence"] or "")[:20] + ("…" if len(r["sequence"] or "") > 20 else "")
                rank_n = int(r["shortlist_rank"]) if pd.notna(r.get("shortlist_rank")) else "—"
                mhc_flag = "✓" if r.get("hc50_source") == "MHC" else ""
                lines.append(
                    f"| {rank_n} | {r['tier']} | {r['safety_class']} | {mic_s} | {hc_s} | {si_s} | "
                    f"{mhc_flag} | "
                    f"{'✓' if r['mw_estimated_flag'] else ''} | "
                    f"{'✓' if r['resistant_strain_flag'] else ''} | "
                    f"`{seq_s}` | {r['length']} | {r['sources']} |"
                )
        lines.append("")

        # Non-human RBC candidates (excluded from shortlist)
        nh = s[
            s["tier"].isin(_RANKED_TIERS) &
            s["safety_class"].isin(_NONHUMAN_CLASSES)
        ].copy()
        nh = nh.sort_values(["safety_class", "best_mic_ug_ml"])
        lines.append(
            "### Non-human RBC candidates (tier A/B, excluded from shortlist)"
        )
        lines.append("")
        if nh.empty:
            lines.append("*None.*")
        else:
            lines.append(
                "| Tier | Safety | Best MIC µg/mL | HC50 µg/mL | SI | "
                "Species | Seq (20 aa) | Sources |"
            )
            lines.append(
                "|------|--------|---------------|------------|-----|"
                "---------|------------|---------|"
            )
            for _, r in nh.iterrows():
                mic_s = f"{r['best_mic_ug_ml']:.3f}" if pd.notna(r["best_mic_ug_ml"]) else "—"
                hc_s = (
                    f"{r['hc50_operator']}{r['hc50_ug_ml']:.1f}"
                    if pd.notna(r.get("hc50_ug_ml"))
                    else "—"
                )
                si_s = (
                    f"{r['si_operator']}{r['selectivity_index']:.1f}"
                    if pd.notna(r.get("selectivity_index"))
                    else "—"
                )
                seq_s = (r["sequence"] or "")[:20] + ("…" if len(r["sequence"] or "") > 20 else "")
                lines.append(
                    f"| {r['tier']} | {r['safety_class']} | {mic_s} | {hc_s} | {si_s} | "
                    f"{r.get('hc50_species','')} | `{seq_s}` | {r['sources']} |"
                )
        lines.append("")

        unranked = (s["tier"] == "Unranked").sum()
        if unranked:
            lines.append(f"*{unranked:,} Unranked peptides not listed (no exact-operator MIC).*")
            lines.append("")

    return "\n".join(lines)


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    print("Loading data …")
    mic_df = pd.read_csv(MIC_CSV)
    tox_df = pd.read_csv(TOX_CSV)
    hemo_df = tox_df[tox_df["assay_type"] == "hemolysis"].copy()
    cyto_df = tox_df[tox_df["assay_type"] == "cytotoxicity"].copy()

    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql("SELECT id, source, sequence, length, mol_type FROM molecules", conn)
    conn.close()

    all_scores = pd.concat(
        [score_pathogen(t, mic_df, mol_df, hemo_df, cyto_df) for t in TARGET_SPECIES],
        ignore_index=True,
    )

    SCORES_CSV.parent.mkdir(parents=True, exist_ok=True)
    all_scores.to_csv(SCORES_CSV, index=False)
    print(f"Wrote {len(all_scores):,} rows → {SCORES_CSV}")

    REPORT_MD.write_text(write_report(all_scores), encoding="utf-8")
    print(f"Wrote report → {REPORT_MD}")

    # ── Console: count table tier A+B × safety ────────────────────────────
    ab_df = all_scores[all_scores["tier"].isin(_RANKED_TIERS)]
    print("\n── Tier A+B: pathogen × safety class ─────────────────────────────────────────")
    header = (
        f"  {'Pathogen':<30}  {'Sel':>4}  {'Prob':>5}  "
        f"{'Sel(nh)':>7}  {'Prob(nh)':>8}  {'Hemo':>4}  {'Unclear':>7}  {'Uncl(data)':>10}  {'No data':>7}"
    )
    print(header)
    for t in TARGET_SPECIES:
        sv = ab_df[ab_df["pathogen"] == t]["safety_class"].value_counts()
        print(
            f"  {t:<30}  {sv.get('Selective',0):>4}  {sv.get('Probable',0):>5}  "
            f"{sv.get('Selective (non-human RBC)',0):>7}  "
            f"{sv.get('Probable (non-human RBC)',0):>8}  "
            f"{sv.get('Hemolytic',0):>4}  {sv.get('Unclear',0):>7}  "
            f"{sv.get('Unclear (data, not low)',0):>10}  {sv.get('No data',0):>7}"
        )

    # ── Console: shortlist size per pathogen ─────────────────────────────
    print("\n── Shortlist size per pathogen (human RBC, tier A/B) ──────────────────────────")
    for t in TARGET_SPECIES:
        n_sl = all_scores[
            (all_scores["pathogen"] == t) & all_scores["shortlist"]
        ].shape[0]
        n_nh = all_scores[
            (all_scores["pathogen"] == t) &
            all_scores["tier"].isin(_RANKED_TIERS) &
            all_scores["safety_class"].isin(_NONHUMAN_CLASSES)
        ].shape[0]
        print(f"  {t:<38}  shortlist: {n_sl:>3}  non-human: {n_nh:>3}")

    # ── Console: DRAMP02403 status ────────────────────────────────────────
    print("\n── DRAMP02403 status ──────────────────────────────────────────────────────────")
    d2403 = all_scores[all_scores["peptide_ids"].str.contains("DRAMP02403", na=False)]
    if d2403.empty:
        print("  DRAMP02403: not found in scores")
    else:
        for _, r in d2403.iterrows():
            print(
                f"  [{r['pathogen']}]  tier={r['tier']}  safety={r['safety_class']}"
                f"  shortlist={r['shortlist']}  MIC={r['best_mic_ug_ml']}"
                f"  HC50={r.get('hc50_ug_ml')}  shortlist_rank={r.get('shortlist_rank')}"
            )


if __name__ == "__main__":
    main()

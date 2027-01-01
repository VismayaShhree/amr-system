#!/usr/bin/env python3
"""
Score AMPs against Phase 1 priority pathogens.

Tiers (per pathogen, species-level MIC match):
  A = best exact-operator (=) MIC <= MIC_CUTOFF, on a resistant strain
  B = best exact-operator MIC <= MIC_CUTOFF, standard or unknown strain
  C = best exact-operator MIC > MIC_CUTOFF
  Unranked = no exact-operator MIC for this pathogen

Same-sequence peptides from DRAMP and APD are merged into one record.

Outputs:
  data/peptide_scores.csv
  data/report_peptides.md

Usage: python score.py
"""
from __future__ import annotations

import re
import sqlite3
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DB = HERE / "../phase-1-intelligence-layer/data/amr.db"
MIC_CSV = HERE / "data/peptide_mic.csv"
SCORES_CSV = HERE / "data/peptide_scores.csv"
REPORT_MD = HERE / "data/report_peptides.md"

# ── Config ────────────────────────────────────────────────────────────────────
MIC_CUTOFF: float = 8.0   # µg/mL; tiers A and B require best exact-operator MIC <= this

# ── Priority pathogens (Phase 1, 25% threshold) ───────────────────────────────
TARGET_SPECIES: list[str] = [
    "Acinetobacter baumannii",
    "Neisseria gonorrhoeae",
    "Escherichia coli",
    "Salmonella enterica",
    "Klebsiella pneumoniae",
]

# Triggering antibiotics from Phase 1 report (alert_20261230_091427.md)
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

# ── Resistant strain detection ────────────────────────────────────────────────
_RESISTANT_RE = re.compile(
    r"\b(?:MRSA|MDR|XDR|PDR|drug[- ]resistant|resistant|ESBL|"
    r"carbapenem[- ]resistant|clinical\s+isolate|VISA|VRSA|"
    r"methicillin[- ]resistant|vancomycin[- ]resistant)\b",
    re.IGNORECASE,
)

EXACT_OPS: frozenset[str] = frozenset({"="})


def is_resistant_strain(strain_note: str | float | None,
                         organism_text: str | float | None) -> bool:
    """True if any field mentions a resistant/clinical strain."""
    for text in (strain_note, organism_text):
        if isinstance(text, str) and _RESISTANT_RE.search(text):
            return True
    return False


# ── Scoring ───────────────────────────────────────────────────────────────────
def score_pathogen(
    target: str,
    mic_df: pd.DataFrame,
    mol_df: pd.DataFrame,
) -> pd.DataFrame:
    """
    Score peptides for one pathogen. Returns one row per unique sequence.
    mol_df must have columns: id, source, sequence, length, mol_type.
    mic_df must have columns from parse_mic.py output.
    """
    rows = mic_df[
        (mic_df["organism_species"] == target) &
        (mic_df["parse_status"].isin(["parsed", "no_sequence"]))
    ].copy()

    if rows.empty:
        return pd.DataFrame()

    # Join sequence and length from molecules table
    mol_id_df = mol_df[["id", "sequence", "length"]].rename(columns={"id": "peptide_id"})
    rows = rows.merge(mol_id_df, on="peptide_id", how="left")
    rows["seq_norm"] = rows["sequence"].str.upper().str.strip().fillna("")

    # Build sequence → {all_ids, all_sources} for DRAMP+APD overlap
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

        exact_rows = grp[
            grp["mic_operator"].isin(EXACT_OPS) & grp["mic_ug_per_ml"].notna()
        ]
        best_mic = (
            float(exact_rows["mic_ug_per_ml"].min())
            if not exact_rows.empty else None
        )

        n_meas = int(grp["mic_ug_per_ml"].notna().sum())
        resistant = bool(
            grp.apply(
                lambda r: is_resistant_strain(
                    r.get("strain_note"), r.get("organism_text")
                ),
                axis=1,
            ).any()
        )
        mw_est = bool(
            grp["conversion_note"].str.contains("MW estimated", na=False).any()
        )

        if best_mic is None:
            tier = "Unranked"
        elif best_mic <= MIC_CUTOFF and resistant:
            tier = "A"
        elif best_mic <= MIC_CUTOFF:
            tier = "B"
        else:
            tier = "C"

        # Merge sources across DRAMP + APD same-sequence overlap
        if seq_norm in seq_index.index:
            all_ids = seq_index.loc[seq_norm, "all_ids"]
            all_sources = sorted(set(seq_index.loc[seq_norm, "all_sources"]))
        else:
            all_ids = list(grp["peptide_id"].unique())
            all_sources = sorted(set(grp["source"].dropna()))

        records.append({
            "pathogen":            target,
            "tier":                tier,
            "peptide_ids":         "; ".join(str(i) for i in all_ids),
            "sequence":            seq_norm,
            "length":              len(seq_norm),
            "best_mic_ug_ml":      round(best_mic, 4) if best_mic is not None else None,
            "n_measurements":      n_meas,
            "resistant_strain_flag": resistant,
            "mw_estimated_flag":   mw_est,
            "sources":             "; ".join(all_sources),
        })

    df = pd.DataFrame(records)
    if df.empty:
        return df

    _TIER_ORD = {"A": 0, "B": 1, "C": 2, "Unranked": 3}
    df["_to"] = df["tier"].map(_TIER_ORD)
    df["_ms"] = df["best_mic_ug_ml"].fillna(1e9)
    df = df.sort_values(["_to", "_ms"]).drop(columns=["_to", "_ms"])
    df = df.reset_index(drop=True)
    df.insert(1, "rank", range(1, len(df) + 1))
    return df


# ── Report writing ────────────────────────────────────────────────────────────
def write_report(all_scores: pd.DataFrame) -> str:
    lines: list[str] = [
        "# Phase 5: AMP Candidate Report",
        "",
        "> **Disclaimer:** This report has no toxicity or hemolysis data.",
        "> MICs come from different laboratories and methods and are not strictly comparable.",
        "> Molar-unit MICs are estimates derived from MW calculated from sequence.",
        "> Unranked peptides (no exact-operator MIC for this pathogen) are listed",
        "> separately with a count only and are not ranked.",
        "",
    ]

    for target in TARGET_SPECIES:
        scores = all_scores[all_scores["pathogen"] == target]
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

        # Tier counts
        tc = scores["tier"].value_counts().to_dict()
        lines.append("### Tier summary")
        lines.append("")
        lines.append("| Tier | Count | Criterion |")
        lines.append("|------|-------|-----------|")
        lines.append(
            f"| A | {tc.get('A', 0)} | exact MIC ≤ {MIC_CUTOFF:.0f} µg/mL, resistant strain |"
        )
        lines.append(
            f"| B | {tc.get('B', 0)} | exact MIC ≤ {MIC_CUTOFF:.0f} µg/mL, standard/unknown strain |"
        )
        lines.append(f"| C | {tc.get('C', 0)} | exact MIC > {MIC_CUTOFF:.0f} µg/mL |")
        lines.append(
            f"| Unranked | {tc.get('Unranked', 0)} | no exact-operator MIC for this pathogen |"
        )
        lines.append("")

        # Top 20
        ranked = scores[scores["tier"] != "Unranked"].head(20)
        if not ranked.empty:
            lines.append("### Top 20 ranked peptides")
            lines.append("")
            lines.append(
                "| Rank | Tier | Best MIC µg/mL | MW est. | Resistant | "
                "Seq (first 20 aa) | Length | Sources |"
            )
            lines.append(
                "|------|------|---------------|---------|-----------|"
                "------------------|--------|---------|"
            )
            for _, r in ranked.iterrows():
                mic_s = (
                    f"{r['best_mic_ug_ml']:.3f}"
                    if pd.notna(r["best_mic_ug_ml"])
                    else "—"
                )
                seq_s = (r["sequence"] or "")[:20]
                if len(r["sequence"] or "") > 20:
                    seq_s += "…"
                mw_s = "✓" if r["mw_estimated_flag"] else ""
                res_s = "✓" if r["resistant_strain_flag"] else ""
                lines.append(
                    f"| {r['rank']} | {r['tier']} | {mic_s} | {mw_s} | {res_s} | "
                    f"`{seq_s}` | {r['length']} | {r['sources']} |"
                )
            lines.append("")

        unranked_n = tc.get("Unranked", 0)
        if unranked_n:
            lines.append(
                f"*{unranked_n:,} Unranked peptide(s) not listed individually "
                f"(no exact-operator MIC for {target}).*"
            )
            lines.append("")

    return "\n".join(lines)


# ── Main ──────────────────────────────────────────────────────────────────────
def main() -> None:
    print("Loading data …")
    mic_df = pd.read_csv(MIC_CSV)
    print(f"  peptide_mic.csv: {len(mic_df):,} rows")

    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql(
        "SELECT id, source, sequence, length, mol_type FROM molecules", conn
    )
    conn.close()
    print(f"  molecules: {len(mol_df):,} rows")

    all_scores = pd.concat(
        [score_pathogen(t, mic_df, mol_df) for t in TARGET_SPECIES],
        ignore_index=True,
    )

    SCORES_CSV.parent.mkdir(parents=True, exist_ok=True)
    all_scores.to_csv(SCORES_CSV, index=False)
    print(f"\nWrote {len(all_scores):,} rows → {SCORES_CSV}")

    report_text = write_report(all_scores)
    REPORT_MD.write_text(report_text, encoding="utf-8")
    print(f"Wrote report → {REPORT_MD}")

    # ── Console output ────────────────────────────────────────────────────────
    print("\n── Tier counts by pathogen ──────────────────────────────────────")
    print(f"  {'Pathogen':<30}  {'A':>5}  {'B':>5}  {'C':>5}  {'Unranked':>8}  {'Total':>6}")
    for t in TARGET_SPECIES:
        s = all_scores[all_scores["pathogen"] == t]
        tc = s["tier"].value_counts().to_dict()
        print(
            f"  {t:<30}  {tc.get('A',0):>5}  {tc.get('B',0):>5}"
            f"  {tc.get('C',0):>5}  {tc.get('Unranked',0):>8}  {len(s):>6}"
        )

    print("\n── Top 5 per pathogen ──────────────────────────────────────────")
    for t in TARGET_SPECIES:
        s = all_scores[(all_scores["pathogen"] == t) & (all_scores["tier"] != "Unranked")]
        print(f"\n  {t}")
        print(
            f"  {'Rk':>3}  {'Tier':>4}  {'MIC µg/mL':>10}  {'Res':>3}  "
            f"{'MW?':>3}  Sequence[:20]"
        )
        for _, r in s.head(5).iterrows():
            mic_s = f"{r['best_mic_ug_ml']:.3f}" if pd.notna(r["best_mic_ug_ml"]) else "—"
            res_s = "Y" if r["resistant_strain_flag"] else "N"
            mw_s = "Y" if r["mw_estimated_flag"] else "N"
            seq_s = (r["sequence"] or "")[:20]
            print(
                f"  {r['rank']:>3}  {r['tier']:>4}  {mic_s:>10}  {res_s:>3}  "
                f"{mw_s:>3}  {seq_s}"
            )


if __name__ == "__main__":
    main()

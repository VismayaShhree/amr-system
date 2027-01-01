#!/usr/bin/env python3
"""
Survey hemolysis / toxicity information available for the 11,400 unique peptides
from DRAMP 4.0 and APD (Sep 2020 snapshot).

Sources checked:
  DRAMP: Hemolytic_activity, Cytotoxicity, Comments columns.
  APD:   No structured toxicity data; 5 FASTA header names mention a keyword.

Classification (per unique sequence, based on the DRAMP entry if present):
  numeric  – at least one field has a numeric measurement (HC50, HD50, EC50,
             IC50, LC50, % hemolysis with a value, etc.) in a hemolysis /
             cytotoxicity context.
  words    – fields mention hemolysis/cytotoxicity but only as qualitative
             statements ("non-hemolytic", "no hemolytic activity", etc.).
  none     – no hemolysis or cytotoxicity information found.

Outputs:
  data/toxicity_coverage.csv   – per-pathogen counts (peptides with MIC ×
                                  numeric / words / no toxicity info)
  stdout                       – column names + examples + count table
"""
from __future__ import annotations

import re
import sqlite3
from pathlib import Path

import pandas as pd

HERE = Path(__file__).parent
DRAMP_XLSX = HERE / "../phase-1-intelligence-layer/data/cache/dramp/dramp_general.xlsx"
APD_FASTA  = HERE / "../phase-1-intelligence-layer/data/cache/apd/apd_sequences.fasta"
MIC_CSV    = HERE / "data/peptide_mic.csv"
DB         = HERE / "../phase-1-intelligence-layer/data/amr.db"
OUT_CSV    = HERE / "data/toxicity_coverage.csv"

TARGET_SPECIES: list[str] = [
    "Acinetobacter baumannii",
    "Neisseria gonorrhoeae",
    "Escherichia coli",
    "Salmonella enterica",
    "Klebsiella pneumoniae",
]

# ── Toxicity classifiers ──────────────────────────────────────────────────────
# "Numeric" = a hemolysis/cytotoxicity field contains a measured numeric value
_NUMERIC_RE = re.compile(
    r"(?:"
    r"(?:HC|HD|EC|IC|LC)\s*(?:50|10)\s*[=:]\s*[\d\.]+\s*(?:µg/ml|ug/ml|µM|uM|mg/l|nM|mM|%|µmol)"
    r"|(?:HC|HD|EC|IC|LC)\s*(?:50|10)\s*=\s*[\d\.]+"
    r"|[\d\.]+\s*(?:µg/ml|ug/ml|µM|uM|mg/l|nM)\s*(?:,|\.|\)).*(?:hemol|lysis|RBC|erythro|cytotox)"
    r"|(?:hemol|lysis|RBC|erythro|cytotox).*[\d\.]+\s*(?:µg/ml|ug/ml|µM|uM|mg/l|nM|mg/ml)"
    r"|[\d\.]+\s*%.*(?:hemol|lysis)"
    r"|(?:hemol|lysis).*[\d\.]+\s*%"
    r"|(?:HD|HC|EC)\s*50\s*[\d\.]+"
    r")",
    re.IGNORECASE,
)

_TOX_KW_RE = re.compile(
    r"\b(?:hemol|hemolyt|lysis|lyti|HC50|HC10|HD50|cytotox|toxic|erythro|RBC|"
    r"viab|cell\s+death|cell\s+line|IC50|LC50|LD50)\b",
    re.IGNORECASE,
)

_NOISE_ONLY_RE = re.compile(
    r"^(?:No (?:hemolysis|hemolytic|cytotoxicity)\s*information(?:\s+found|\s+or\s+data\s+found[^.]*)\.|"
    r"No cytotoxicity information found\.?)$",
    re.IGNORECASE | re.DOTALL,
)


def classify_toxicity(ha: str | float, cyto: str | float, comments: str | float) -> str:
    """Return 'numeric', 'words', or 'none'."""
    texts = [str(t) if not isinstance(t, float) else "" for t in (ha, cyto, comments)]
    # strip standard no-information boilerplate
    meaningful = [t for t in texts if t and not _NOISE_ONLY_RE.match(t.strip())]
    if not meaningful:
        return "none"
    combined = " ".join(meaningful)
    if _NUMERIC_RE.search(combined):
        return "numeric"
    if _TOX_KW_RE.search(combined):
        return "words"
    return "none"


# ── Helpers ───────────────────────────────────────────────────────────────────
def load_apd_sequences(fasta_path: Path) -> set[str]:
    seqs: set[str] = set()
    buf: list[str] = []
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if buf:
                    seqs.add("".join(buf).upper())
                buf = []
            else:
                buf.append(line)
    if buf:
        seqs.add("".join(buf).upper())
    return seqs


def main() -> None:
    print("Loading DRAMP xlsx …")
    dramp = pd.read_excel(DRAMP_XLSX)

    # ── Step 1: show toxicity columns + examples ──────────────────────────────
    tox_cols = ["Hemolytic_activity", "Cytotoxicity", "Comments", "Activity"]
    tox_kws_re = re.compile(r"hemol|hc50|hc10|cytotox|toxic|viab|lysis|erythro", re.I)
    numeric_context_re = re.compile(
        r"\d[\d\.]*\s*(?:µg/ml|ug/ml|µM|uM|mg/L|nM|mg/ml|%)", re.I
    )

    print("\n── Toxicity-related columns in DRAMP xlsx ──────────────────────────")
    for col in tox_cols:
        if col not in dramp.columns:
            continue
        vals = dramp[col].dropna().astype(str)
        has_tox = vals[vals.apply(lambda x: bool(tox_kws_re.search(x)))]
        has_num = vals[vals.apply(
            lambda x: bool(tox_kws_re.search(x)) and bool(numeric_context_re.search(x))
        )]
        not_noise = vals[vals.apply(lambda x: not _NOISE_ONLY_RE.match(x.strip()))]
        print(f"\n  Column: {col!r}")
        print(f"    non-null rows:             {len(vals):>6,}")
        print(f"    with any tox keyword:      {len(has_tox):>6,}")
        print(f"    with numeric measurement:  {len(has_num):>6,}")
        print(f"    non-boilerplate text:      {len(not_noise):>6,}")
        print(f"    5 examples:")
        for i, v in enumerate(has_tox.head(5)):
            print(f"      [{i+1}] {v[:120]!r}")

    print("\n── APD FASTA toxicity keyword check ────────────────────────────────")
    tox_re = re.compile(r"hemol|hc50|cytotox|toxic|lyti", re.I)
    with open(APD_FASTA) as f:
        headers = [l.strip()[1:] for l in f if l.startswith(">")]
    tox_hdrs = [h for h in headers if tox_re.search(h)]
    print(f"  Sequences with tox keyword in FASTA header: {len(tox_hdrs)} / {len(headers)}")
    for h in tox_hdrs[:5]:
        print(f"    {h[:120]!r}")

    # ── Step 2: classify toxicity per DRAMP entry ─────────────────────────────
    print("\nClassifying toxicity for all DRAMP entries …")
    dramp["tox_class"] = dramp.apply(
        lambda r: classify_toxicity(
            r.get("Hemolytic_activity", float("nan")),
            r.get("Cytotoxicity", float("nan")),
            r.get("Comments", float("nan")),
        ),
        axis=1,
    )

    # ── Step 3: unique sequences across DRAMP + APD ───────────────────────────
    dramp_seqs = (
        dramp.dropna(subset=["Sequence"])
        .assign(seq_norm=dramp["Sequence"].str.upper().str.strip())
        [["DRAMP_ID", "seq_norm", "tox_class"]]
        .rename(columns={"DRAMP_ID": "dramp_id"})
    )
    apd_seqs = load_apd_sequences(APD_FASTA)

    # Build per-sequence toxicity (from DRAMP where available)
    seq_tox: dict[str, str] = {}
    for _, row in dramp_seqs.iterrows():
        s = row["seq_norm"]
        if s:
            # if multiple DRAMP entries share a sequence, 'numeric' wins over 'words' over 'none'
            prev = seq_tox.get(s, "none")
            new = row["tox_class"]
            if new == "numeric" or (new == "words" and prev == "none"):
                seq_tox[s] = new
            else:
                seq_tox[s] = prev

    all_unique_seqs = set(seq_tox.keys()) | apd_seqs
    # APD-only sequences have no DRAMP record → tox = "none"
    for s in apd_seqs:
        if s not in seq_tox:
            seq_tox[s] = "none"

    n_unique = len(all_unique_seqs)
    n_numeric = sum(1 for v in seq_tox.values() if v == "numeric")
    n_words   = sum(1 for v in seq_tox.values() if v == "words")
    n_none    = sum(1 for v in seq_tox.values() if v == "none")

    print(f"\n── Unique peptide sequences ─────────────────────────────────────")
    print(f"  DRAMP sequences:              {len(dramp_seqs):>7,}")
    print(f"  APD sequences:                {len(apd_seqs):>7,}")
    print(f"  Unique across both:           {n_unique:>7,}")
    print(f"  → with numeric tox data:      {n_numeric:>7,} ({n_numeric/n_unique*100:.1f}%)")
    print(f"  → with words-only tox data:   {n_words:>7,} ({n_words/n_unique*100:.1f}%)")
    print(f"  → no toxicity information:    {n_none:>7,} ({n_none/n_unique*100:.1f}%)")

    # ── Step 4: 10 raw numeric examples ──────────────────────────────────────
    print("\n── 10 raw numeric toxicity strings (Hemolytic_activity) ─────────")
    ha = dramp["Hemolytic_activity"].dropna().astype(str)
    numeric_ha = ha[ha.apply(
        lambda x: bool(_NUMERIC_RE.search(x)) and not _NOISE_ONLY_RE.match(x.strip())
    )]
    for i, v in enumerate(list(numeric_ha)[:10]):
        print(f"  [{i+1}] {v[:200]!r}")

    # ── Step 5: per-pathogen overlap with MIC data ────────────────────────────
    print("\nLoading peptide_mic.csv …")
    mic_df = pd.read_csv(MIC_CSV)

    # Get sequences for each peptide_id from molecules DB
    conn = sqlite3.connect(DB)
    mol_df = pd.read_sql(
        "SELECT id, sequence FROM molecules WHERE mol_type='peptide'", conn
    )
    conn.close()
    mol_df["seq_norm"] = mol_df["sequence"].str.upper().str.strip().fillna("")
    pid_to_seq = dict(zip(mol_df["id"], mol_df["seq_norm"]))

    exact_mic = mic_df[
        mic_df["mic_operator"].isin(["="]) &
        mic_df["mic_ug_per_ml"].notna()
    ].copy()
    exact_mic["seq_norm"] = exact_mic["peptide_id"].map(pid_to_seq).fillna("")

    print("\n── Per-pathogen toxicity coverage ───────────────────────────────")
    header = (
        f"  {'Pathogen':<30}  {'w/ MIC':>6}  {'MIC+num_tox':>11}  "
        f"{'MIC+words':>9}  {'MIC+none':>8}"
    )
    print(header)

    csv_rows: list[dict] = []
    for target in TARGET_SPECIES:
        t_rows = exact_mic[exact_mic["organism_species"] == target]
        seqs_with_mic = set(t_rows["seq_norm"].unique()) - {""}
        n_mic = len(seqs_with_mic)

        n_num = sum(1 for s in seqs_with_mic if seq_tox.get(s, "none") == "numeric")
        n_wrd = sum(1 for s in seqs_with_mic if seq_tox.get(s, "none") == "words")
        n_no  = sum(1 for s in seqs_with_mic if seq_tox.get(s, "none") == "none")

        print(
            f"  {target:<30}  {n_mic:>6,}  {n_num:>11,}  {n_wrd:>9,}  {n_no:>8,}"
        )
        csv_rows.append({
            "pathogen":                target,
            "peptides_with_exact_mic": n_mic,
            "mic_and_numeric_tox":     n_num,
            "mic_and_words_tox":       n_wrd,
            "mic_and_no_tox":          n_no,
        })

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(csv_rows).to_csv(OUT_CSV, index=False)
    print(f"\nWrote {OUT_CSV}")

    # Overall across all 5 pathogens (union)
    all_seqs_with_mic: set[str] = set()
    for target in TARGET_SPECIES:
        t_rows = exact_mic[exact_mic["organism_species"] == target]
        all_seqs_with_mic |= set(t_rows["seq_norm"].unique()) - {""}
    n_all = len(all_seqs_with_mic)
    n_all_num = sum(1 for s in all_seqs_with_mic if seq_tox.get(s, "none") == "numeric")
    n_all_wrd = sum(1 for s in all_seqs_with_mic if seq_tox.get(s, "none") == "words")
    n_all_no  = sum(1 for s in all_seqs_with_mic if seq_tox.get(s, "none") == "none")
    print(
        f"\n  {'All 5 pathogens (union)':<30}  {n_all:>6,}  {n_all_num:>11,}  "
        f"{n_all_wrd:>9,}  {n_all_no:>8,}"
    )


if __name__ == "__main__":
    main()

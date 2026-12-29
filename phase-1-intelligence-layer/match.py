"""Matching engine: aggregated resistance -> candidate molecules."""

from __future__ import annotations

import sqlite3
from collections import defaultdict

from .config import (
    normalize_organism, ANTIBIOTIC_DRUG_CLASS, _CLASS_ANTIBIOTICS,
    DEFAULT_RESISTANCE_THRESHOLD, DEFAULT_TOP_N, DEFAULT_MIN_ISOLATES,
)
from .schema import AggregatedResistance, MatchResult, Molecule
from .store import get_aggregated_alerts, _row_to_molecule


def match_all_alerts(
    conn: sqlite3.Connection,
    min_pct: float = DEFAULT_RESISTANCE_THRESHOLD,
    min_isolates: int = DEFAULT_MIN_ISOLATES,
    top_n: int = DEFAULT_TOP_N,
) -> list[MatchResult]:
    alerts = get_aggregated_alerts(conn, min_pct, min_isolates)
    by_pathogen: dict[str, list[AggregatedResistance]] = defaultdict(list)
    for a in alerts:
        key = normalize_organism(a.pathogen)
        by_pathogen[key].append(a)

    results = []
    for pathogen, pathogen_alerts in by_pathogen.items():
        excluded_classes = {a.drug_class for a in pathogen_alerts}
        excluded_names = set()
        for cls in excluded_classes:
            excluded_names.update(_CLASS_ANTIBIOTICS.get(cls, set()))

        candidates = _find_candidates(conn, pathogen, top_n * 2)
        candidates = _exclude_drug_class(candidates, excluded_names)
        candidates = _rank_candidates(candidates, pathogen)

        peptides = [m for m in candidates if m.mol_type == "peptide"][:top_n]
        small_mols = [m for m in candidates if m.mol_type == "small_molecule"][:top_n]

        if peptides or small_mols:
            results.append(MatchResult(
                pathogen=pathogen,
                alerts=sorted(pathogen_alerts, key=lambda a: -a.weighted_pct),
                peptides=peptides,
                small_molecules=small_mols,
            ))

    results.sort(key=lambda r: -max(a.weighted_pct for a in r.alerts))
    return results


def _find_candidates(conn: sqlite3.Connection, pathogen: str, limit: int) -> list[Molecule]:
    genus = pathogen.split()[0] if " " in pathogen else pathogen
    cur = conn.execute(
        "SELECT * FROM molecules WHERE target_organisms LIKE ?",
        (f"%{pathogen}%",),
    )
    exact = [_row_to_molecule(r) for r in cur.fetchall()]
    if len(exact) < limit:
        exact_ids = {m.id for m in exact}
        cur = conn.execute(
            "SELECT * FROM molecules WHERE target_organisms LIKE ?",
            (f"%{genus}%",),
        )
        for r in cur.fetchall():
            m = _row_to_molecule(r)
            if m.id not in exact_ids:
                exact_ids.add(m.id)
                exact.append(m)
    return exact


def get_match_type(mol: Molecule, pathogen: str) -> str:
    """Check if molecule has exact species or genus-level match."""
    pathogen_lower = pathogen.lower()
    for org in mol.target_organisms:
        if pathogen_lower in org.lower():
            return "exact"
    genus = pathogen.split()[0].lower() if " " in pathogen else pathogen.lower()
    for org in mol.target_organisms:
        if genus in org.lower():
            return "genus"
    return "genus"


def _exclude_drug_class(candidates: list[Molecule], excluded_names: set[str]) -> list[Molecule]:
    """Remove molecules whose name contains an antibiotic in the excluded drug classes."""
    kept = []
    for m in candidates:
        if m.source == "chembl":
            name_lower = m.name.lower()
            if any(ab in name_lower for ab in excluded_names):
                continue
        kept.append(m)
    return kept


def _rank_candidates(candidates: list[Molecule], target: str) -> list[Molecule]:
    target_lower = target.lower()
    genus_lower = target.split()[0].lower() if " " in target else target.lower()

    def score(mol: Molecule) -> tuple[int, float]:
        exact = 0
        best_mic = float("inf")
        for org in mol.target_organisms:
            if target_lower in org.lower():
                exact = 1
        for act in mol.activity_data:
            org = act.get("organism", "").lower()
            if target_lower in org or genus_lower in org:
                try:
                    mic = float(act["mic_value"])
                    best_mic = min(best_mic, mic)
                except (ValueError, KeyError):
                    pass
        return (-exact, best_mic)

    return sorted(candidates, key=score)

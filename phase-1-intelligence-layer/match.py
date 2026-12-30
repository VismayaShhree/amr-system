"""Matching engine: aggregated resistance -> candidate molecules."""

from __future__ import annotations

import sqlite3
from collections import defaultdict

from rdkit import Chem

from .config import (
    normalize_organism, ANTIBIOTIC_DRUG_CLASS, _CLASS_ANTIBIOTICS,
    DEFAULT_RESISTANCE_THRESHOLD, DEFAULT_TOP_N, DEFAULT_MIN_ISOLATES,
)
from .schema import AggregatedResistance, MatchResult, Molecule
from .store import get_aggregated_alerts, _row_to_molecule

# SMARTS for structure-based drug class detection
_QUINOLONE = Chem.MolFromSmarts("[#6]1~[#6](~[#8])~[#6](~[#6](=O)~[#8])~[#6]~[#7]~[#6]~1")
_BETALACTAM = Chem.MolFromSmarts("C(=O)1NCC1")
_SULFONAMIDE = Chem.MolFromSmarts("[#16](=O)(=O)[#7]")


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
        candidates, removed = _exclude_drug_class(candidates, excluded_classes, excluded_names)
        candidates = _rank_candidates(candidates, pathogen)

        if removed:
            parts = [f"{count} {cls}" for cls, count in sorted(removed.items())]
            print(f"[match] {pathogen}: excluded {sum(removed.values())} candidates ({', '.join(parts)})")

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


def _exclude_drug_class(
    candidates: list[Molecule],
    excluded_classes: set[str],
    excluded_names: set[str],
) -> tuple[list[Molecule], dict[str, int]]:
    """Remove molecules matching excluded drug classes by structure (SMARTS) or name."""
    kept = []
    removed: dict[str, int] = {}
    for m in candidates:
        if m.mol_type != "small_molecule":
            kept.append(m)
            continue
        hit_class = _detect_drug_class_structure(m.smiles, excluded_classes)
        if not hit_class:
            name_lower = m.name.lower()
            for cls in excluded_classes:
                names = _CLASS_ANTIBIOTICS.get(cls, set())
                if any(ab in name_lower for ab in names):
                    hit_class = cls
                    break
        if hit_class:
            removed[hit_class] = removed.get(hit_class, 0) + 1
        else:
            kept.append(m)
    return kept, removed


def _detect_drug_class_structure(smiles: str | None, excluded: set[str]) -> str | None:
    """Check SMILES against SMARTS patterns for excluded drug classes."""
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    if "Fluoroquinolones" in excluded and mol.HasSubstructMatch(_QUINOLONE):
        return "Fluoroquinolones"
    if "Sulfonamides" in excluded and mol.HasSubstructMatch(_SULFONAMIDE):
        return "Sulfonamides"
    if mol.HasSubstructMatch(_BETALACTAM):
        bl_class = _classify_betalactam(mol)
        if bl_class and bl_class in excluded:
            return bl_class
    return None


def _classify_betalactam(mol) -> str | None:
    """Distinguish penicillin / cephalosporin / carbapenem by fused ring."""
    ri = mol.GetRingInfo()
    bl_ring = None
    for ring in ri.AtomRings():
        if len(ring) == 4:
            syms = {mol.GetAtomWithIdx(i).GetSymbol() for i in ring}
            if "N" in syms:
                bl_ring = set(ring)
                break
    if not bl_ring:
        return None
    for ring in ri.AtomRings():
        if len(ring) == 4:
            continue
        if len(bl_ring & set(ring)) >= 2:
            syms = {mol.GetAtomWithIdx(i).GetSymbol() for i in ring}
            if "S" in syms and len(ring) == 5:
                return "Penicillins"
            if "S" in syms and len(ring) == 6:
                return "Cephalosporins"
            if "S" not in syms and len(ring) == 5:
                return "Carbapenems"
    return None


_STRAIN_RANK = {"resistant": 0, "unknown": 1, "susceptible": 2}


def _rank_candidates(candidates: list[Molecule], target: str) -> list[Molecule]:
    target_lower = target.lower()
    genus_lower = target.split()[0].lower() if " " in target else target.lower()

    def score(mol: Molecule) -> tuple[int, int, float]:
        exact = 0
        best_strain = 2
        best_mic = float("inf")
        for org in mol.target_organisms:
            if target_lower in org.lower():
                exact = 1
        for act in mol.activity_data:
            org = act.get("organism", "").lower()
            if target_lower in org or genus_lower in org:
                strain_rank = _STRAIN_RANK.get(act.get("strain_type", "unknown"), 1)
                best_strain = min(best_strain, strain_rank)
                try:
                    mic = float(act["mic_value"])
                    best_mic = min(best_mic, mic)
                except (ValueError, KeyError):
                    pass
        return (-exact, best_strain, best_mic)

    return sorted(candidates, key=score)

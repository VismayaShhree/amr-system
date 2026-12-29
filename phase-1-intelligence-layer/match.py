"""Matching engine: resistance records -> candidate molecules."""

from __future__ import annotations

import json
import sqlite3

from .config import normalize_organism, DEFAULT_RESISTANCE_THRESHOLD, DEFAULT_TOP_N
from .schema import MatchResult, Molecule, ResistanceRecord
from .store import get_resistance_alerts, _row_to_molecule


def find_candidates(
    conn: sqlite3.Connection,
    resistance: ResistanceRecord,
    top_n: int = DEFAULT_TOP_N,
) -> MatchResult:
    """Find molecules with known activity against the resistant pathogen."""
    canonical = normalize_organism(resistance.pathogen)
    genus = canonical.split()[0] if " " in canonical else canonical

    # Exact species match
    cur = conn.execute(
        "SELECT * FROM molecules WHERE target_organisms LIKE ?",
        (f"%{canonical}%",),
    )
    exact = [_row_to_molecule(r) for r in cur.fetchall()]

    # Genus-level fallback
    if len(exact) < top_n:
        cur = conn.execute(
            "SELECT * FROM molecules WHERE target_organisms LIKE ? AND id NOT IN ({})".format(
                ",".join(f"'{m.id}'" for m in exact) if exact else "''"
            ),
            (f"%{genus}%",),
        )
        genus_hits = [_row_to_molecule(r) for r in cur.fetchall()]
    else:
        genus_hits = []

    candidates = exact + genus_hits
    candidates = _rank_candidates(candidates, canonical)
    return MatchResult(
        resistance=resistance,
        candidates=candidates[:top_n],
    )


def match_all_alerts(
    conn: sqlite3.Connection,
    min_pct: float = DEFAULT_RESISTANCE_THRESHOLD,
    top_n: int = DEFAULT_TOP_N,
) -> list[MatchResult]:
    """Run matching for all high-resistance records."""
    alerts = get_resistance_alerts(conn, min_pct)
    seen = set()
    results = []
    for alert in alerts:
        key = normalize_organism(alert.pathogen)
        if key in seen:
            continue
        seen.add(key)
        result = find_candidates(conn, alert, top_n)
        if result.candidates:
            results.append(result)
    return results


def _rank_candidates(candidates: list[Molecule], target: str) -> list[Molecule]:
    """Sort by: exact species match first, then by best MIC value."""
    def score(mol: Molecule) -> tuple[int, float]:
        exact = 0
        best_mic = float("inf")
        target_lower = target.lower()
        for org in mol.target_organisms:
            if target_lower in org.lower():
                exact = 1
        for act in mol.activity_data:
            org = act.get("organism", "").lower()
            if target_lower in org or target.split()[0].lower() in org:
                try:
                    mic = float(act["mic_value"])
                    best_mic = min(best_mic, mic)
                except (ValueError, KeyError):
                    pass
        return (-exact, best_mic)

    return sorted(candidates, key=score)

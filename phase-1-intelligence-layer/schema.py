"""Data structures for the Intelligence Layer."""

from __future__ import annotations

import json
from dataclasses import dataclass, field, asdict


@dataclass
class Molecule:
    id: str
    name: str
    source: str
    source_id: str
    mol_type: str  # "peptide" or "small_molecule"
    sequence: str | None = None
    smiles: str | None = None
    target_organisms: list[str] = field(default_factory=list)
    activity_data: list[dict] = field(default_factory=list)
    length: int | None = None
    source_url: str | None = None
    fetched_at: str = ""

    def to_dict(self) -> dict:
        return asdict(self)

    def to_db_row(self) -> dict:
        return {
            "id": self.id,
            "name": self.name,
            "source": self.source,
            "source_id": self.source_id,
            "sequence": self.sequence,
            "smiles": self.smiles,
            "mol_type": self.mol_type,
            "target_organisms": json.dumps(self.target_organisms),
            "activity_data": json.dumps(self.activity_data),
            "length": self.length,
            "source_url": self.source_url,
            "fetched_at": self.fetched_at,
        }


@dataclass
class ResistanceRecord:
    country: str
    who_region: str
    year: int
    specimen: str
    pathogen: str
    antibiotic: str
    total_isolates: int
    resistant_count: int
    percent_resistant: float

    def to_dict(self) -> dict:
        return asdict(self)


@dataclass
class MatchResult:
    resistance: ResistanceRecord
    candidates: list[Molecule] = field(default_factory=list)

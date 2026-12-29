"""SQLite storage for molecules and resistance records."""

from __future__ import annotations

import json
import sqlite3
from pathlib import Path

from .config import DB_PATH, DATA_DIR
from .schema import Molecule, ResistanceRecord

_SCHEMA = """
CREATE TABLE IF NOT EXISTS molecules (
    id TEXT PRIMARY KEY,
    name TEXT NOT NULL,
    source TEXT NOT NULL,
    source_id TEXT,
    sequence TEXT,
    smiles TEXT,
    mol_type TEXT NOT NULL,
    target_organisms TEXT,
    activity_data TEXT,
    length INTEGER,
    source_url TEXT,
    fetched_at TEXT
);

CREATE TABLE IF NOT EXISTS resistance (
    id INTEGER PRIMARY KEY AUTOINCREMENT,
    country TEXT,
    who_region TEXT,
    year INTEGER,
    specimen TEXT,
    pathogen TEXT NOT NULL,
    antibiotic TEXT NOT NULL,
    total_isolates INTEGER,
    resistant_count INTEGER,
    percent_resistant REAL,
    UNIQUE(country, year, specimen, pathogen, antibiotic)
);

CREATE INDEX IF NOT EXISTS idx_molecules_source ON molecules(source);
CREATE INDEX IF NOT EXISTS idx_resistance_pathogen ON resistance(pathogen);
CREATE INDEX IF NOT EXISTS idx_resistance_pct ON resistance(percent_resistant);
"""


def init_db(db_path: Path = DB_PATH) -> sqlite3.Connection:
    db_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(db_path))
    conn.row_factory = sqlite3.Row
    conn.executescript(_SCHEMA)
    return conn


def upsert_molecules(conn: sqlite3.Connection, molecules: list[Molecule]) -> int:
    sql = """
        INSERT OR REPLACE INTO molecules
        (id, name, source, source_id, sequence, smiles, mol_type,
         target_organisms, activity_data, length, source_url, fetched_at)
        VALUES (:id, :name, :source, :source_id, :sequence, :smiles, :mol_type,
                :target_organisms, :activity_data, :length, :source_url, :fetched_at)
    """
    rows = [m.to_db_row() for m in molecules]
    conn.executemany(sql, rows)
    conn.commit()
    return len(rows)


def upsert_resistance(conn: sqlite3.Connection, records: list[ResistanceRecord]) -> int:
    sql = """
        INSERT OR REPLACE INTO resistance
        (country, who_region, year, specimen, pathogen, antibiotic,
         total_isolates, resistant_count, percent_resistant)
        VALUES (:country, :who_region, :year, :specimen, :pathogen, :antibiotic,
                :total_isolates, :resistant_count, :percent_resistant)
    """
    rows = [r.to_dict() for r in records]
    conn.executemany(sql, rows)
    conn.commit()
    return len(rows)


def get_molecules_by_organism(conn: sqlite3.Connection, organism: str) -> list[Molecule]:
    cur = conn.execute(
        "SELECT * FROM molecules WHERE target_organisms LIKE ?",
        (f"%{organism}%",),
    )
    return [_row_to_molecule(r) for r in cur.fetchall()]


def get_resistance_alerts(
    conn: sqlite3.Connection, min_pct: float = 50.0
) -> list[ResistanceRecord]:
    cur = conn.execute(
        "SELECT * FROM resistance WHERE percent_resistant >= ? ORDER BY percent_resistant DESC",
        (min_pct,),
    )
    return [_row_to_resistance(r) for r in cur.fetchall()]


def get_stats(conn: sqlite3.Connection) -> dict:
    mol_count = conn.execute("SELECT COUNT(*) FROM molecules").fetchone()[0]
    res_count = conn.execute("SELECT COUNT(*) FROM resistance").fetchone()[0]
    sources = conn.execute(
        "SELECT source, COUNT(*) FROM molecules GROUP BY source"
    ).fetchall()
    return {
        "molecules": mol_count,
        "resistance_records": res_count,
        "molecules_by_source": {r[0]: r[1] for r in sources},
    }


def _row_to_molecule(row: sqlite3.Row) -> Molecule:
    return Molecule(
        id=row["id"],
        name=row["name"],
        source=row["source"],
        source_id=row["source_id"],
        sequence=row["sequence"],
        smiles=row["smiles"],
        mol_type=row["mol_type"],
        target_organisms=json.loads(row["target_organisms"] or "[]"),
        activity_data=json.loads(row["activity_data"] or "[]"),
        length=row["length"],
        source_url=row["source_url"],
        fetched_at=row["fetched_at"],
    )


def _row_to_resistance(row: sqlite3.Row) -> ResistanceRecord:
    return ResistanceRecord(
        country=row["country"],
        who_region=row["who_region"],
        year=row["year"],
        specimen=row["specimen"],
        pathogen=row["pathogen"],
        antibiotic=row["antibiotic"],
        total_isolates=row["total_isolates"],
        resistant_count=row["resistant_count"],
        percent_resistant=row["percent_resistant"],
    )

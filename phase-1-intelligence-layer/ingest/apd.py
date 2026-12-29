"""APD ingestor — FASTA download for antimicrobial peptides."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import requests

from ..config import URLS
from ..schema import Molecule
from .base import BaseIngestor


class ApdIngestor(BaseIngestor):
    source_name = "apd"

    def fetch(self) -> Path:
        out = self.cache_dir / "apd_sequences.fasta"
        if self.is_cache_fresh() and out.exists():
            return out
        url = URLS["apd_fasta"]
        print(f"[apd] downloading FASTA from {url}")
        resp = requests.get(url, timeout=120)
        resp.raise_for_status()
        out.write_bytes(resp.content)
        self.mark_fetched()
        return out

    def parse(self, path: Path) -> list[dict]:
        from Bio import SeqIO

        records = []
        for record in SeqIO.parse(str(path), "fasta"):
            header = record.description
            records.append({
                "id": record.id,
                "name": _extract_name(header),
                "sequence": str(record.seq),
                "header": header,
            })
        return records

    def normalize(self, records: list[dict]) -> list[Molecule]:
        now = datetime.now().isoformat()
        molecules = []
        for rec in records:
            apd_id = rec["id"]
            seq = rec["sequence"]
            mol = Molecule(
                id=f"apd_{apd_id}",
                name=rec["name"],
                source="apd",
                source_id=apd_id,
                mol_type="peptide",
                sequence=seq,
                target_organisms=[],
                activity_data=[],
                length=len(seq),
                source_url=f"https://aps.unmc.edu/peptide/{apd_id}",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules


def _extract_name(header: str) -> str:
    """Pull peptide name from FASTA header. Format varies."""
    parts = header.split("|")
    if len(parts) >= 2:
        return parts[1].strip()
    parts = header.split(None, 1)
    return parts[1].strip() if len(parts) > 1 else parts[0]

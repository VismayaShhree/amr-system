"""DRAMP ingestor — downloads Excel from DRAMP website."""

from __future__ import annotations

from datetime import datetime
from pathlib import Path

import requests

from ..config import URLS
from ..schema import Molecule
from .base import BaseIngestor


class DrampIngestor(BaseIngestor):
    source_name = "dramp"

    def fetch(self) -> Path:
        out = self.cache_dir / "dramp_general.xlsx"
        if self.is_cache_fresh() and out.exists():
            return out
        url = URLS["dramp_general"]
        print(f"[dramp] downloading from {url}")
        headers = {
            "User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36",
            "Accept": "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet,*/*",
            "Referer": "http://dramp.cpu-bioinfor.org/downloads/",
        }
        resp = requests.get(url, timeout=120, headers=headers)
        resp.raise_for_status()
        out.write_bytes(resp.content)
        self.mark_fetched()
        return out

    def parse(self, path: Path) -> list[dict]:
        import openpyxl

        wb = openpyxl.load_workbook(path, read_only=True)
        ws = wb.active
        rows = list(ws.iter_rows(values_only=True))
        if not rows:
            return []
        headers = [str(h).strip().lower() if h else f"col_{i}" for i, h in enumerate(rows[0])]
        records = []
        for row in rows[1:]:
            rec = dict(zip(headers, row))
            if rec.get("dramp_id") or rec.get("name"):
                records.append(rec)
        wb.close()
        return records

    def normalize(self, records: list[dict]) -> list[Molecule]:
        now = datetime.now().isoformat()
        molecules = []
        for rec in records:
            dramp_id = str(rec.get("dramp_id", "")).strip()
            if not dramp_id:
                continue
            name = str(rec.get("name", dramp_id)).strip()
            sequence = str(rec.get("sequence", "")).strip() or None
            target_orgs = _parse_targets(rec.get("target_organism") or rec.get("target organism") or "")
            activity = _parse_activity(rec)
            mol = Molecule(
                id=f"dramp_{dramp_id}",
                name=name,
                source="dramp",
                source_id=dramp_id,
                mol_type="peptide",
                sequence=sequence,
                target_organisms=target_orgs,
                activity_data=activity,
                length=len(sequence) if sequence else None,
                source_url=f"http://dramp.cpu-bioinfor.org/browse/peptideDetail.php?id={dramp_id}",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules


def _parse_targets(raw: str) -> list[str]:
    if not raw or str(raw).lower() == "nan":
        return []
    return [t.strip() for t in str(raw).replace(";", ",").split(",") if t.strip()]


def _parse_activity(rec: dict) -> list[dict]:
    activity = []
    mic = rec.get("mic") or rec.get("mic (μg/ml)") or rec.get("mic(μg/ml)")
    if mic and str(mic).lower() not in ("nan", "none", "-", ""):
        activity.append({
            "organism": str(rec.get("target_organism") or rec.get("target organism") or "").strip(),
            "mic_value": str(mic).strip(),
            "mic_unit": "μg/mL",
            "assay_type": "MIC",
        })
    return activity

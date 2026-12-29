"""GLASS ingestor — WHO resistance surveillance data."""

from __future__ import annotations

import csv
from datetime import datetime
from pathlib import Path

import requests

from ..config import URLS
from ..schema import ResistanceRecord
from .base import BaseIngestor


class GlassIngestor(BaseIngestor):
    source_name = "glass"

    def fetch(self) -> Path:
        out = self.cache_dir / "glass_compiled.csv"
        if self.is_cache_fresh() and out.exists():
            return out
        url = URLS["glass_csv"]
        print(f"[glass] downloading from {url}")
        resp = requests.get(url, timeout=120)
        resp.raise_for_status()
        out.write_text(resp.text, encoding="utf-8")
        self.mark_fetched()
        return out

    def parse(self, path: Path) -> list[dict]:
        records = []
        with open(path, encoding="utf-8") as f:
            reader = csv.DictReader(f)
            for row in reader:
                records.append(row)
        return records

    def normalize(self, records: list[dict]) -> list[ResistanceRecord]:
        results = []
        for rec in records:
            try:
                total = _safe_int(
                    rec.get("TotalSpecimenIsolates")
                    or rec.get("TotalSpecimens")
                    or rec.get("Total", 0)
                )
                resistant = _safe_int(
                    rec.get("Resistant")
                    or rec.get("ResistantSpecimens")
                    or rec.get("resistant_count", 0)
                )
                pct_raw = rec.get("PercentResistant")
                if pct_raw and str(pct_raw).strip():
                    pct = float(str(pct_raw).strip())
                elif total > 0:
                    pct = (resistant / total) * 100.0
                else:
                    continue
                interpretable = _safe_int(rec.get("InterpretableAST", 0))
                actual_total = interpretable if interpretable > 0 else total
                rr = ResistanceRecord(
                    country=rec.get("CountryTerritoryArea") or rec.get("country") or "",
                    who_region=rec.get("WHORegionName") or rec.get("who_region") or "",
                    year=_safe_int(rec.get("Year") or rec.get("year") or 0),
                    specimen=rec.get("Specimen") or rec.get("specimen") or "",
                    pathogen=rec.get("PathogenName") or rec.get("pathogen") or "",
                    antibiotic=rec.get("AbTargets") or rec.get("AbClass") or rec.get("antibiotic") or "",
                    total_isolates=actual_total,
                    resistant_count=resistant,
                    percent_resistant=round(pct, 2),
                )
                if rr.pathogen:
                    results.append(rr)
            except (ValueError, TypeError):
                continue
        return results


def _safe_int(val) -> int:
    try:
        return int(float(str(val).strip()))
    except (ValueError, TypeError):
        return 0

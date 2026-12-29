"""DBAASP ingestor — paginated REST API."""

from __future__ import annotations

import json
import time
from datetime import datetime
from pathlib import Path

import requests

from ..config import URLS, DBAASP_PAGE_SIZE, DBAASP_DELAY
from ..schema import Molecule
from .base import BaseIngestor


class DbaaspIngestor(BaseIngestor):
    source_name = "dbaasp"

    def fetch(self) -> Path:
        out = self.cache_dir / "dbaasp_peptides.json"
        if self.is_cache_fresh() and out.exists():
            return out
        base_url = URLS["dbaasp_api"]
        all_peptides = []
        offset = 0
        while True:
            url = f"{base_url}/peptides?top={DBAASP_PAGE_SIZE}&skip={offset}"
            print(f"[dbaasp] fetching offset={offset}")
            try:
                resp = requests.get(url, timeout=60)
                resp.raise_for_status()
                data = resp.json()
            except (requests.RequestException, json.JSONDecodeError) as e:
                print(f"[dbaasp] error at offset={offset}: {e}")
                break
            peptides = data if isinstance(data, list) else data.get("peptides", data.get("results", []))
            if not peptides:
                break
            all_peptides.extend(peptides)
            if len(peptides) < DBAASP_PAGE_SIZE:
                break
            offset += DBAASP_PAGE_SIZE
            time.sleep(DBAASP_DELAY)
        out.write_text(json.dumps(all_peptides, indent=2))
        self.mark_fetched()
        print(f"[dbaasp] fetched {len(all_peptides)} peptides total")
        return out

    def parse(self, path: Path) -> list[dict]:
        return json.loads(path.read_text())

    def normalize(self, records: list[dict]) -> list[Molecule]:
        now = datetime.now().isoformat()
        molecules = []
        for rec in records:
            pid = str(rec.get("id", "")).strip()
            if not pid:
                continue
            name = rec.get("name") or rec.get("peptideName") or f"DBAASP-{pid}"
            sequence = rec.get("sequence") or rec.get("aminoAcidSequence") or None
            targets = []
            activity = []
            for act in rec.get("targetActivities", []):
                org = act.get("targetOrganism") or act.get("organism") or ""
                if org:
                    targets.append(org)
                mic = act.get("mic") or act.get("value")
                if mic:
                    activity.append({
                        "organism": org,
                        "mic_value": str(mic),
                        "mic_unit": act.get("unit", "μg/mL"),
                        "assay_type": "MIC",
                    })
            mol = Molecule(
                id=f"dbaasp_{pid}",
                name=str(name).strip(),
                source="dbaasp",
                source_id=pid,
                mol_type="peptide",
                sequence=str(sequence).strip() if sequence else None,
                target_organisms=list(set(targets)),
                activity_data=activity,
                length=len(sequence) if sequence else None,
                source_url=f"https://dbaasp.org/peptide/{pid}",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules

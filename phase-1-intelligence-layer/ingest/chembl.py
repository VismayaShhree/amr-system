"""ChEMBL ingestor — uses chembl_webresource_client for MIC data."""

from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

from ..config import PRIORITY_PATHOGENS
from ..schema import Molecule
from .base import BaseIngestor


class ChemblIngestor(BaseIngestor):
    source_name = "chembl"

    def fetch(self) -> Path:
        out = self.cache_dir / "chembl_mic.json"
        if self.is_cache_fresh() and out.exists():
            return out

        from chembl_webresource_client.new_client import new_client

        target_client = new_client.target
        activity_client = new_client.activity
        molecule_client = new_client.molecule

        MAX_PER_TARGET = 500
        all_records = []
        for pathogen in PRIORITY_PATHOGENS:
            print(f"[chembl] querying targets for {pathogen}")
            try:
                targets = target_client.filter(
                    organism__icontains=pathogen.split()[0],
                    target_type="ORGANISM",
                )
                target_ids = [t["target_chembl_id"] for t in targets if t.get("target_chembl_id")]
            except Exception as e:
                print(f"[chembl] target query failed for {pathogen}: {e}")
                continue
            if not target_ids:
                print(f"[chembl] no targets found for {pathogen}")
                continue
            for tid in target_ids[:3]:
                print(f"[chembl]   activities for {tid}")
                try:
                    activities = activity_client.filter(
                        target_chembl_id=tid,
                        standard_type="MIC",
                        standard_relation="=",
                    ).only([
                        "molecule_chembl_id", "canonical_smiles",
                        "standard_value", "standard_units",
                        "target_organism",
                    ])
                    count = 0
                    for act in activities:
                        act["_pathogen"] = pathogen
                        all_records.append(dict(act))
                        count += 1
                        if count >= MAX_PER_TARGET:
                            print(f"[chembl]   capped at {MAX_PER_TARGET} for {tid}")
                            break
                    print(f"[chembl]   got {count} records for {tid}")
                except Exception as e:
                    print(f"[chembl]   error for {tid}: {e}")
                    continue

        out.write_text(json.dumps(all_records, indent=2))
        self.mark_fetched()
        print(f"[chembl] fetched {len(all_records)} MIC records")
        return out

    def parse(self, path: Path) -> list[dict]:
        return json.loads(path.read_text())

    def normalize(self, records: list[dict]) -> list[Molecule]:
        now = datetime.now().isoformat()
        by_mol: dict[str, dict] = {}
        for rec in records:
            mid = rec.get("molecule_chembl_id", "")
            if not mid:
                continue
            if mid not in by_mol:
                by_mol[mid] = {
                    "smiles": rec.get("canonical_smiles"),
                    "targets": [],
                    "activities": [],
                }
            org = rec.get("target_organism") or rec.get("_pathogen", "")
            if org:
                by_mol[mid]["targets"].append(org)
            val = rec.get("standard_value")
            if val:
                by_mol[mid]["activities"].append({
                    "organism": org,
                    "mic_value": str(val),
                    "mic_unit": rec.get("standard_units", "nM"),
                    "assay_type": "MIC",
                })

        molecules = []
        for mid, data in by_mol.items():
            mol = Molecule(
                id=f"chembl_{mid}",
                name=mid,
                source="chembl",
                source_id=mid,
                mol_type="small_molecule",
                smiles=data["smiles"],
                target_organisms=list(set(data["targets"])),
                activity_data=data["activities"],
                source_url=f"https://www.ebi.ac.uk/chembl/compound_report_card/{mid}/",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules

"""ChEMBL ingestor — uses chembl_webresource_client for MIC data."""

from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

import re

from ..config import PRIORITY_PATHOGENS
from ..schema import Molecule
from .base import BaseIngestor

# Markers matched with word boundaries (\b) where possible.
# Phrases with internal spaces use boundary on outer edges only.
# "-" in a marker: matched literally (hyphens are non-word chars, so \b sits outside them).
RESISTANT_MARKERS = [
    # whole-word acronyms and gene families
    r"\bmrsa\b",
    r"\bvrsa\b",
    r"\bvre\b",
    r"\besbl\b",
    r"\bkpc\b",
    r"\bndm\b",
    r"\boxa-48\b",
    r"\bvim\b",
    r"\bimp-",           # IMP-1, IMP-2, etc — prefix match after boundary
    r"\bctx-m\b",
    r"\bmdr\b",
    r"\bxdr\b",
    # resistance phrases (outer word boundaries, internal spaces literal)
    r"\bresistan",       # covers: resistant, resistance, resistants
    r"\bcarbapenem.resistant\b",
    r"\bmethicillin.resistant\b",
    r"\bmultidrug.resistant\b",
    r"\bmulti.drug.resistant\b",
    r"\bpan.resistant\b",
    r"\bquinolone.resistant\b",
    r"\bvancomycin.resistant\b",
    r"\bcolistin.resistant\b",
    r"\bfluoroquinolone.resistant\b",
    r"\bcephalosporin.resistant\b",
    r"\bpenicillin.resistant\b",
    r"\bdrug.resistant\b",
    r"\bextended.spectrum\b",    # extended-spectrum or extended spectrum
    r"\bbeta.lactamase\b",       # beta-lactamase or beta lactamase
    r"\bcarbapenemase\b",
    r"\bmultidrug\b",            # standalone (multidrug-resistant captured above too)
    r"\btransconjugant\b",
    r".producing\b",             # ESBL-producing, carbapenemase-producing, etc
]

SUSCEPTIBLE_MARKERS = [
    r"\bsusceptible\b",
    r"\bsensitive strain\b",
    r"\bsensitive isolate\b",
    r"\bdrug.sensitive\b",
    r"\batcc\b",
    r"\btype strain\b",
    r"\breference strain\b",
    r"\bwild.type\b",
]

_RES_PATTERNS = [re.compile(m, re.IGNORECASE) for m in RESISTANT_MARKERS]
_SUS_PATTERNS = [re.compile(m, re.IGNORECASE) for m in SUSCEPTIBLE_MARKERS]


def classify_strain(assay_desc: str) -> str:
    if not assay_desc:
        return "unknown"
    for pat in _RES_PATTERNS:
        if pat.search(assay_desc):
            return "resistant"
    for pat in _SUS_PATTERNS:
        if pat.search(assay_desc):
            return "susceptible"
    return "unknown"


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
                        "target_organism", "assay_description",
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
        rejected = {"no_id": 0, "bad_units": 0, "bad_value": 0}
        for rec in records:
            mid = rec.get("molecule_chembl_id", "")
            if not mid:
                rejected["no_id"] += 1
                continue
            units = rec.get("standard_units", "")
            if units != "ug.mL-1":
                rejected["bad_units"] += 1
                continue
            try:
                val = float(rec.get("standard_value", 0))
            except (ValueError, TypeError):
                rejected["bad_value"] += 1
                continue
            if val <= 0:
                rejected["bad_value"] += 1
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
            assay_desc = rec.get("assay_description") or ""
            strain = classify_strain(assay_desc)
            by_mol[mid]["activities"].append({
                "organism": org,
                "mic_value": str(val),
                "mic_unit": "ug/mL",
                "assay_type": "MIC",
                "assay_description": assay_desc,
                "strain_type": strain,
            })

        total_rejected = sum(rejected.values())
        print(f"[chembl] rejected {total_rejected}/{len(records)} raw records: "
              f"{rejected['bad_units']} wrong units, {rejected['bad_value']} MIC<=0 or unparseable, "
              f"{rejected['no_id']} no molecule ID")

        mol_ids = list(by_mol.keys())
        mol_meta = self._fetch_molecule_metadata(mol_ids)

        molecules = []
        for mid, data in by_mol.items():
            meta = mol_meta.get(mid, {})
            name = meta.get("pref_name") or mid
            mol = Molecule(
                id=f"chembl_{mid}",
                name=name,
                source="chembl",
                source_id=mid,
                mol_type="small_molecule",
                smiles=data["smiles"],
                target_organisms=list(set(data["targets"])),
                activity_data=data["activities"],
                max_phase=meta.get("max_phase"),
                source_url=f"https://www.ebi.ac.uk/chembl/compound_report_card/{mid}/",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules

    def _fetch_molecule_metadata(self, mol_ids: list[str]) -> dict[str, dict]:
        """Batch-fetch max_phase and pref_name for ChEMBL molecules."""
        from chembl_webresource_client.new_client import new_client
        molecule_client = new_client.molecule
        result = {}
        batch_size = 50
        for i in range(0, len(mol_ids), batch_size):
            batch = mol_ids[i : i + batch_size]
            print(f"[chembl] fetching molecule metadata {i+1}-{min(i+batch_size, len(mol_ids))}/{len(mol_ids)}")
            try:
                mols = molecule_client.filter(
                    molecule_chembl_id__in=",".join(batch)
                ).only(["molecule_chembl_id", "max_phase", "pref_name"])
                for m in mols:
                    mid = m.get("molecule_chembl_id")
                    if mid:
                        result[mid] = {
                            "max_phase": m.get("max_phase"),
                            "pref_name": m.get("pref_name"),
                        }
            except Exception as e:
                print(f"[chembl] metadata batch error: {e}")
                continue
        return result

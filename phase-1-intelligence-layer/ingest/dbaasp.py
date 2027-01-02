"""DBAASP ingestor — two-stage paginated REST API with resume support."""

from __future__ import annotations

import json
import time
from datetime import datetime
from pathlib import Path

import requests

from ..config import URLS, DBAASP_LIST_ENDPOINT, DBAASP_DETAIL_ENDPOINT, DBAASP_DELAY
from ..schema import Molecule
from .base import BaseIngestor


class DbaaspIngestor(BaseIngestor):
    source_name = "dbaasp"

    @property
    def _ids_path(self) -> Path:
        return self.cache_dir / "ids.json"

    @property
    def _details_dir(self) -> Path:
        d = self.cache_dir / "details"
        d.mkdir(exist_ok=True)
        return d

    def _get(self, url: str, retries: int = 3) -> dict | list:
        for attempt in range(retries + 1):
            resp = requests.get(url, timeout=60)
            if resp.status_code == 403:
                raise PermissionError(
                    f"[dbaasp] HTTP 403 Forbidden from {url} — the server refused the "
                    "request. DBAASP may require authentication, or the endpoint URL has "
                    "changed. Stopping."
                )
            if resp.status_code == 429 or resp.status_code >= 500:
                if attempt < retries:
                    print(
                        f"[dbaasp] HTTP {resp.status_code}, retry {attempt + 1}/{retries} "
                        "in 30 s"
                    )
                    time.sleep(30)
                    continue
            resp.raise_for_status()
            return resp.json()
        raise RuntimeError("unreachable")  # pragma: no cover

    def fetch(self) -> Path:
        if self.is_cache_fresh() and self._ids_path.exists():
            return self._ids_path

        base = URLS["dbaasp_api"]
        list_url = base + DBAASP_LIST_ENDPOINT
        detail_tmpl = base + DBAASP_DETAIL_ENDPOINT
        details_dir = self._details_dir

        # ── Stage A: collect all peptide IDs ─────────────────────────────────
        if not self._ids_path.exists() or self.force:
            print("[dbaasp] Stage A: probing list with limit=100")
            probe = self._get(f"{list_url}?limit=100&offset=0")
            time.sleep(DBAASP_DELAY)
            items = (
                probe
                if isinstance(probe, list)
                else (
                    probe.get("results")
                    or probe.get("peptides")
                    or probe.get("data")
                    or probe.get("items")
                    or probe.get("content")
                    or []
                )
            )
            if not items:
                raise ValueError(
                    "[dbaasp] list endpoint returned 0 peptides — aborting. "
                    "No cache written."
                )
            cap = len(items)
            print(f"[dbaasp] server returned {cap} items for limit=100; using page size {cap}")

            all_ids: list[int] = [p["id"] for p in items if "id" in p]
            offset = cap
            while True:
                data = self._get(f"{list_url}?limit={cap}&offset={offset}")
                time.sleep(DBAASP_DELAY)
                batch = (
                    data
                    if isinstance(data, list)
                    else (
                        data.get("results")
                        or data.get("peptides")
                        or data.get("data")
                        or data.get("items")
                        or data.get("content")
                        or []
                    )
                )
                if not batch:
                    break
                all_ids.extend(p["id"] for p in batch if "id" in p)
                print(f"[dbaasp] Stage A: {len(all_ids)} IDs collected (offset={offset})")
                if len(batch) < cap:
                    break
                offset += cap

            if not all_ids:
                raise ValueError(
                    "[dbaasp] no IDs collected after paging — aborting. No cache written."
                )
            self._ids_path.write_text(json.dumps(all_ids))
            print(f"[dbaasp] Stage A done: {len(all_ids)} IDs saved")
        else:
            all_ids = json.loads(self._ids_path.read_text())
            print(f"[dbaasp] Stage A: loaded {len(all_ids)} cached IDs")

        # ── Stage B: fetch each detail record, skipping already saved ─────────
        for i, pid in enumerate(all_ids):
            out = details_dir / f"{pid}.json"
            if out.exists():
                continue
            url = detail_tmpl.format(id=pid)
            detail = self._get(url)
            out.write_text(json.dumps(detail))
            if (i + 1) % 100 == 0:
                done = sum(1 for p in all_ids if (details_dir / f"{p}.json").exists())
                print(f"[dbaasp] Stage B: {done}/{len(all_ids)} saved")
            time.sleep(DBAASP_DELAY)

        # ── Completeness check before marking cache valid ─────────────────────
        saved = sum(1 for pid in all_ids if (details_dir / f"{pid}.json").exists())
        if saved != len(all_ids):
            raise RuntimeError(
                f"[dbaasp] completeness check failed: {saved} detail files for "
                f"{len(all_ids)} IDs. Re-run to resume from where it stopped."
            )
        self.mark_fetched()
        print(f"[dbaasp] done: {saved} peptides saved")
        return self._ids_path

    def parse(self, path: Path) -> list[dict]:
        ids = json.loads(path.read_text())
        details_dir = self.cache_dir / "details"
        records = []
        for pid in ids:
            f = details_dir / f"{pid}.json"
            if f.exists():
                records.append(json.loads(f.read_text()))
        return records

    def normalize(self, records: list[dict]) -> list[Molecule]:
        now = datetime.now().isoformat()
        molecules = []
        for rec in records:
            pid = str(rec.get("id", "")).strip()
            if not pid:
                continue
            name = rec.get("name") or rec.get("peptideName") or f"DBAASP-{pid}"

            # Use top-level sequence; if empty, join monomer chains with "/"
            sequence = (rec.get("sequence") or rec.get("aminoAcidSequence") or "").strip()
            if not sequence:
                chains = [
                    (m.get("sequence") or m.get("aminoAcidSequence") or "").strip()
                    for m in rec.get("monomers", [])
                ]
                sequence = "/".join(c for c in chains if c) or None

            # target_organisms: collect from each activity's nested targetSpecies.name;
            # the top-level targetSpecies list is empty for multi-chain peptides like Distinctin.
            def _species_name(act: dict) -> str:
                ts = act.get("targetSpecies")
                if isinstance(ts, dict):
                    return ts.get("name", "").strip()
                if isinstance(ts, str):
                    return ts.strip()
                # fallback for alternate schemas
                return (
                    act.get("targetOrganism") or act.get("organism") or act.get("species") or ""
                ).strip()

            def _norm_act(act: dict, source: str, monomer_index: int | None = None) -> dict:
                entry = dict(act)
                entry["_activity_source"] = source
                if monomer_index is not None:
                    entry["_monomer_index"] = monomer_index
                # activityMeasureValue is the plain string; activityMeasureGroup.name is the same
                entry["measure"] = (
                    act.get("activityMeasureValue")
                    or (act.get("activityMeasureGroup") or {}).get("name")
                    or act.get("measureName")
                    or act.get("measure")
                )
                entry["species"] = _species_name(act)
                entry["concentration"] = (
                    act.get("concentration")
                    or act.get("concentrationString")
                    or act.get("value")
                )
                # unit is a nested object {name, description}
                raw_unit = act.get("unit")
                entry["unit"] = raw_unit.get("name") if isinstance(raw_unit, dict) else raw_unit
                entry["note"] = act.get("note")
                # medium is a nested object {name, description}
                raw_med = act.get("medium")
                entry["medium"] = raw_med.get("name") if isinstance(raw_med, dict) else raw_med
                # NOTE: DBAASP's "activity" field is its own ug/mL conversion and is WRONG
                # when the sequence is empty (example: id 1 Distinctin, 14.5 uM gives
                # 0.26129, which equals 14.5 × 18.02 g/mol, the weight of water).
                # Downstream code must use concentration and unit and convert with its own MW.
                entry["activity_as_given_unsafe"] = act.get("activity")
                return entry

            all_acts = (
                list(rec.get("targetActivities", []))
                + list(rec.get("hemoliticCytotoxicActivities", []))
                + [a for m in rec.get("monomers", []) for a in m.get("targetActivities", [])]
                + [a for m in rec.get("monomers", []) for a in m.get("hemoliticCytotoxicActivities", [])]
            )
            target_organisms = list({_species_name(a) for a in all_acts if _species_name(a)})

            activity_data: list[dict] = []
            for act in rec.get("targetActivities", []):
                activity_data.append(_norm_act(act, "targetActivity"))
            for act in rec.get("hemoliticCytotoxicActivities", []):
                activity_data.append(_norm_act(act, "hemolytic"))
            for idx, monomer in enumerate(rec.get("monomers", [])):
                for act in monomer.get("targetActivities", []):
                    activity_data.append(_norm_act(act, "monomer_targetActivity", idx))
                for act in monomer.get("hemoliticCytotoxicActivities", []):
                    activity_data.append(_norm_act(act, "monomer_hemolytic", idx))

            # pubmedId is nested: article.pubmed.pubmedId
            pubmed_ids = [
                (a.get("pubmed") or {}).get("pubmedId") or a.get("pubmedId") or a.get("pmid")
                for a in rec.get("articles", [])
                if (a.get("pubmed") or {}).get("pubmedId") or a.get("pubmedId") or a.get("pmid")
            ]
            # Keep raw blocks for downstream audit/reprocessing
            activity_data.append({
                "_type": "_metadata",
                "pubmed_ids": pubmed_ids,
                "raw_monomers": rec.get("monomers", []),
                "raw_target_activities": rec.get("targetActivities", []),
                "raw_hemolytic": rec.get("hemoliticCytotoxicActivities", []),
            })

            mol = Molecule(
                id=f"dbaasp_{pid}",
                name=str(name).strip(),
                source="dbaasp",
                source_id=pid,
                mol_type="peptide",
                sequence=sequence,
                target_organisms=target_organisms,
                activity_data=activity_data,
                length=len(sequence.replace("/", "")) if sequence else None,
                source_url=f"https://dbaasp.org/peptide/{pid}",
                fetched_at=now,
            )
            molecules.append(mol)
        return molecules

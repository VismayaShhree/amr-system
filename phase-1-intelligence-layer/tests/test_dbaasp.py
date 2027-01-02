"""Tests for DbaaspIngestor with mocked HTTP responses (no network)."""

import json
import sys
import tempfile
from pathlib import Path
from unittest.mock import MagicMock, patch

# Make the package importable when run directly
sys.path.insert(0, str(Path(__file__).resolve().parent.parent.parent))

# ---------------------------------------------------------------------------
# Import shim: the package dir is named with hyphens, so we load it manually.
# ---------------------------------------------------------------------------
import importlib.util as _ilu

def _load_pkg_module(rel: str, alias: str):
    root = Path(__file__).resolve().parent.parent
    path = root / rel.replace(".", "/")
    if not path.suffix:
        path = path.with_suffix(".py")
    spec = _ilu.spec_from_file_location(alias, path)
    mod = _ilu.module_from_spec(spec)
    sys.modules[alias] = mod
    spec.loader.exec_module(mod)
    return mod

# Load in dependency order so relative imports resolve
_config = _load_pkg_module("config", "p1_config")
_schema = _load_pkg_module("schema", "p1_schema")
_base_src = (Path(__file__).resolve().parent.parent / "ingest" / "base.py").read_text()
# Patch relative imports in base.py
_base_src = _base_src.replace("from ..config import", "from p1_config import")
_base_src = _base_src.replace("from ..schema import", "from p1_schema import")
_base_mod_spec = _ilu.spec_from_loader("p1_ingest_base", loader=None)
import types as _types
_base_mod = _types.ModuleType("p1_ingest_base")
exec(compile(_base_src, "base.py", "exec"), _base_mod.__dict__)
sys.modules["p1_ingest_base"] = _base_mod

_dbaasp_src = (Path(__file__).resolve().parent.parent / "ingest" / "dbaasp.py").read_text()
_dbaasp_src = _dbaasp_src.replace("from ..config import", "from p1_config import")
_dbaasp_src = _dbaasp_src.replace("from ..schema import", "from p1_schema import")
_dbaasp_src = _dbaasp_src.replace("from .base import", "from p1_ingest_base import")
_dbaasp_mod = _types.ModuleType("p1_ingest_dbaasp")
exec(compile(_dbaasp_src, "dbaasp.py", "exec"), _dbaasp_mod.__dict__)
sys.modules["p1_ingest_dbaasp"] = _dbaasp_mod

DbaaspIngestor = _dbaasp_mod.DbaaspIngestor


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _resp(status: int, data=None) -> MagicMock:
    r = MagicMock()
    r.status_code = status
    r.json.return_value = data
    if status >= 400:
        from requests import HTTPError
        r.raise_for_status.side_effect = HTTPError(f"HTTP {status}")
    else:
        r.raise_for_status.return_value = None
    return r


# Fixtures use real DBAASP API field names confirmed by live check 2027-01-02.
# targetSpecies is a nested object {name}, unit/medium are {name, description} objects.
# pubmedId lives under article.pubmed.pubmedId.
DETAIL_1 = {
    "id": 1,
    "name": "Distinctin",
    "sequence": "NLVSGLIEARKYLEQLREQFANKFAKSMEKL",
    "targetActivities": [
        {
            "activityMeasureValue": "MIC",
            "activityMeasureGroup": {"name": "MIC"},
            "targetSpecies": {"name": "Escherichia coli"},
            "concentration": "14.5",
            "unit": {"name": "µM", "description": ""},
            "note": None,
            "medium": {"name": "MHB", "description": "Mueller Hinton Broth"},
            "activity": 0.26129,
        }
    ],
    "hemoliticCytotoxicActivities": [],
    "monomers": [],
    "targetSpecies": [],
    "articles": [{"pubmed": {"pubmedId": "12345"}}],
}

DETAIL_MULTI = {
    "id": 42,
    "name": "MultiChain",
    "sequence": "",
    "targetActivities": [],
    "hemoliticCytotoxicActivities": [],
    "monomers": [
        {
            "sequence": "ACDEF",
            "targetActivities": [
                {
                    "activityMeasureValue": "MIC",
                    "activityMeasureGroup": {"name": "MIC"},
                    "targetSpecies": {"name": "S. aureus"},
                    "concentration": "8.0",
                    "unit": {"name": "µg/mL", "description": ""},
                    "note": None,
                    "medium": None,
                    "activity": 8.0,
                }
            ],
            "hemoliticCytotoxicActivities": [
                {
                    "activityMeasureValue": "HC50",
                    "activityMeasureGroup": {"name": "HC50"},
                    "targetSpecies": None,
                    "concentration": "100.0",
                    "unit": {"name": "µg/mL", "description": ""},
                    "note": None,
                    "medium": None,
                    "activity": 100.0,
                }
            ],
        },
        {
            "sequence": "GHIKL",
            "targetActivities": [],
            "hemoliticCytotoxicActivities": [],
        },
    ],
    "targetSpecies": [],
    "articles": [{"pubmed": {"pubmedId": "99999"}}],
}


# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

def test_normal_record():
    print("=== test_normal_record ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=True)
        # totalCount=2, cap=2 → offset=2 >= 2, no second list page needed
        side = [
            _resp(200, {"data": [{"id": 1}, {"id": 2}], "totalCount": 2}),
            _resp(200, DETAIL_1),
            _resp(200, {"id": 2, "name": "P2", "sequence": "CC",
                        "targetActivities": [], "hemoliticCytotoxicActivities": [],
                        "monomers": [], "targetSpecies": [], "articles": []}),
        ]
        with patch("requests.get", side_effect=side), patch("time.sleep"):
            path = ing.fetch()

        records = ing.parse(path)
        assert len(records) == 2, f"expected 2 records, got {len(records)}"

        mols = ing.normalize(records)
        assert len(mols) == 2
        mol = mols[0]
        assert mol.name == "Distinctin"
        assert mol.sequence == "NLVSGLIEARKYLEQLREQFANKFAKSMEKL"
        assert "Escherichia coli" in mol.target_organisms
        acts = [a for a in mol.activity_data if a.get("_type") != "_metadata"]
        assert acts[0]["measure"] == "MIC"
        assert acts[0]["activity_as_given_unsafe"] == 0.26129
        meta = next(a for a in mol.activity_data if a.get("_type") == "_metadata")
        assert "12345" in meta["pubmed_ids"]
        assert ing._meta_path.exists(), "meta.json must exist after successful fetch"
    print("PASS\n")


def test_multichain_empty_sequence():
    print("=== test_multichain_empty_sequence ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=True)
        # totalCount=1, cap=1 → offset=1 >= 1, no second list page needed
        side = [
            _resp(200, {"data": [{"id": 42}], "totalCount": 1}),
            _resp(200, DETAIL_MULTI),
        ]
        with patch("requests.get", side_effect=side), patch("time.sleep"):
            path = ing.fetch()

        records = ing.parse(path)
        mols = ing.normalize(records)
        assert len(mols) == 1
        mol = mols[0]
        assert mol.sequence == "ACDEF/GHIKL", f"got {mol.sequence!r}"
        assert mol.length == 10, f"expected 10, got {mol.length}"
        ma = [a for a in mol.activity_data if a.get("_activity_source") == "monomer_targetActivity"]
        assert len(ma) == 1
        assert ma[0]["measure"] == "MIC"
        mh = [a for a in mol.activity_data if a.get("_activity_source") == "monomer_hemolytic"]
        assert len(mh) == 1
        assert mh[0]["measure"] == "HC50"
        meta = next(a for a in mol.activity_data if a.get("_type") == "_metadata")
        assert meta["raw_monomers"] == DETAIL_MULTI["monomers"]
        assert "99999" in meta["pubmed_ids"]
    print("PASS\n")


def test_403_raises_no_cache():
    print("=== test_403_raises_no_cache ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=True)
        with patch("requests.get", return_value=_resp(403)), patch("time.sleep"):
            try:
                ing.fetch()
                raise AssertionError("expected PermissionError, none raised")
            except PermissionError as e:
                assert "403" in str(e), f"error missing '403': {e}"
        assert not ing._ids_path.exists(), "ids.json must not exist after 403"
        assert not ing._meta_path.exists(), "meta.json must not exist (mark_fetched not called)"
    print("PASS\n")


def test_empty_data_raises():
    print("=== test_empty_data_raises ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=True)
        with patch("requests.get",
                   return_value=_resp(200, {"data": [], "totalCount": 0})), \
             patch("time.sleep"):
            try:
                ing.fetch()
                raise AssertionError("expected ValueError, none raised")
            except ValueError as e:
                assert "0 peptides" in str(e) or "no IDs" in str(e), str(e)
        assert not ing._ids_path.exists(), "ids.json must not exist after empty data"
        assert not ing._meta_path.exists(), "meta.json must not exist"
    print("PASS\n")


def test_id_count_mismatch():
    print("=== test_id_count_mismatch ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=True)
        # Server says totalCount=5 but only 3 IDs exist: pages run until empty
        side = [
            _resp(200, {"data": [{"id": 1}, {"id": 2}], "totalCount": 5}),  # cap=2
            _resp(200, {"data": [{"id": 3}], "totalCount": 5}),              # offset=2
            _resp(200, {"data": [], "totalCount": 5}),                        # offset=4, empty → break
        ]
        with patch("requests.get", side_effect=side), patch("time.sleep"):
            try:
                ing.fetch()
                raise AssertionError("expected RuntimeError, none raised")
            except RuntimeError as e:
                assert "3" in str(e) and "5" in str(e), \
                    f"error must contain both counts: {e}"
        assert not ing._ids_path.exists(), "ids.json must not exist after count mismatch"
        assert not ing._meta_path.exists(), "meta.json must not exist"
    print("PASS\n")


def test_resume_skips_saved():
    print("=== test_resume_skips_saved ===")
    with tempfile.TemporaryDirectory() as td:
        ing = DbaaspIngestor(cache_dir=Path(td), force=False)
        ing.cache_dir.mkdir(parents=True, exist_ok=True)
        # Pre-create ids.json and one already-saved detail
        ing._ids_path.write_text(json.dumps([1, 2, 3]))
        _ = ing._details_dir  # create details/ dir
        (ing._details_dir / "1.json").write_text(json.dumps({"id": 1, "name": "Pre-saved",
            "sequence": "AA", "targetActivities": [], "hemoliticCytotoxicActivities": [],
            "monomers": [], "targetSpecies": [], "articles": []}))

        d2 = {"id": 2, "name": "D2", "sequence": "BB", "targetActivities": [],
              "hemoliticCytotoxicActivities": [], "monomers": [], "targetSpecies": [], "articles": []}
        d3 = {"id": 3, "name": "D3", "sequence": "CC", "targetActivities": [],
              "hemoliticCytotoxicActivities": [], "monomers": [], "targetSpecies": [], "articles": []}

        called_urls: list[str] = []

        def mock_get(url, **kwargs):
            called_urls.append(url)
            if "/peptides/2" in url:
                return _resp(200, d2)
            if "/peptides/3" in url:
                return _resp(200, d3)
            return _resp(200, [])

        with patch("requests.get", side_effect=mock_get), patch("time.sleep"):
            ing.fetch()

        assert not any("/peptides/1" in u for u in called_urls), \
            f"ID 1 was re-fetched, calls={called_urls}"
        assert (ing._details_dir / "2.json").exists()
        assert (ing._details_dir / "3.json").exists()
        assert ing._meta_path.exists(), "meta.json must exist after successful fetch"
        print(f"  requests made: {called_urls}")
    print("PASS\n")


if __name__ == "__main__":
    test_normal_record()
    test_multichain_empty_sequence()
    test_403_raises_no_cache()
    test_empty_data_raises()
    test_id_count_mismatch()
    test_resume_skips_saved()
    print("All tests passed.")

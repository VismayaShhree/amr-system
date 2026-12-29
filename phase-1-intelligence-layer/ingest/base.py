"""Base ingestor with download caching."""

from __future__ import annotations

import json
import time
from abc import ABC, abstractmethod
from datetime import datetime, timedelta
from pathlib import Path

from ..config import CACHE_DIR, CACHE_TTL_DAYS
from ..schema import Molecule, ResistanceRecord


class BaseIngestor(ABC):
    source_name: str = ""

    def __init__(self, cache_dir: Path = CACHE_DIR, force: bool = False):
        self.cache_dir = cache_dir / self.source_name
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        self.force = force
        self._meta_path = self.cache_dir / "meta.json"

    def is_cache_fresh(self) -> bool:
        if self.force:
            return False
        if not self._meta_path.exists():
            return False
        meta = json.loads(self._meta_path.read_text())
        fetched = datetime.fromisoformat(meta["fetched_at"])
        ttl = CACHE_TTL_DAYS.get(self.source_name, 30)
        return datetime.now() - fetched < timedelta(days=ttl)

    def mark_fetched(self):
        self._meta_path.write_text(json.dumps({
            "fetched_at": datetime.now().isoformat(),
            "source": self.source_name,
        }))

    @abstractmethod
    def fetch(self) -> Path | list[Path]:
        """Download raw data. Return path(s) to cached file(s)."""

    @abstractmethod
    def parse(self, paths: Path | list[Path]) -> list[dict]:
        """Parse raw files into dicts."""

    @abstractmethod
    def normalize(self, records: list[dict]) -> list[Molecule] | list[ResistanceRecord]:
        """Convert parsed dicts to schema objects."""

    def run(self) -> list[Molecule] | list[ResistanceRecord]:
        if self.is_cache_fresh():
            print(f"[{self.source_name}] using cached data")
        else:
            print(f"[{self.source_name}] fetching fresh data...")
        paths = self.fetch()
        raw = self.parse(paths)
        result = self.normalize(raw)
        print(f"[{self.source_name}] {len(result)} records")
        return result

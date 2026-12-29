"""Orchestrator: ingest -> store -> match -> report."""

from __future__ import annotations

from pathlib import Path

from .config import DEFAULT_RESISTANCE_THRESHOLD, DEFAULT_TOP_N, DEFAULT_MIN_ISOLATES, REPORT_DIR
from .store import init_db, upsert_molecules, upsert_resistance, get_stats
from .ingest.dramp import DrampIngestor
from .ingest.dbaasp import DbaaspIngestor
from .ingest.chembl import ChemblIngestor
from .ingest.apd import ApdIngestor
from .ingest.glass import GlassIngestor
from .match import match_all_alerts
from .report import generate_report


def run_ingest(force: bool = False):
    """Fetch all sources and store in SQLite."""
    conn = init_db()
    ingestors = [
        DrampIngestor(force=force),
        DbaaspIngestor(force=force),
        ApdIngestor(force=force),
        GlassIngestor(force=force),
    ]
    # ChEMBL is slower, add separately
    try:
        ingestors.append(ChemblIngestor(force=force))
    except Exception as e:
        print(f"[pipeline] ChEMBL ingestor init failed: {e}")

    for ing in ingestors:
        try:
            result = ing.run()
            if ing.source_name == "glass":
                n = upsert_resistance(conn, result)
                print(f"[pipeline] stored {n} resistance records from {ing.source_name}")
            else:
                n = upsert_molecules(conn, result)
                print(f"[pipeline] stored {n} molecules from {ing.source_name}")
        except Exception as e:
            print(f"[pipeline] {ing.source_name} failed: {e}")
            continue

    stats = get_stats(conn)
    print(f"\n[pipeline] DB stats: {stats}")
    conn.close()
    return stats


def run_match(min_pct: float = DEFAULT_RESISTANCE_THRESHOLD, top_n: int = DEFAULT_TOP_N):
    """Run matching engine on stored data."""
    conn = init_db()
    results = match_all_alerts(conn, min_pct, DEFAULT_MIN_ISOLATES, top_n)
    conn.close()
    print(f"[pipeline] {len(results)} pathogen matches found")
    for r in results:
        top_pct = max(a.weighted_pct for a in r.alerts)
        print(f"  {r.pathogen}: {len(r.peptides)} peptides, "
              f"{len(r.small_molecules)} small molecules "
              f"(top resistance {top_pct:.1f}%)")
    return results


def run_report(
    min_pct: float = DEFAULT_RESISTANCE_THRESHOLD,
    top_n: int = DEFAULT_TOP_N,
    output_dir: Path = REPORT_DIR,
    use_llm: bool = True,
):
    """Generate alert report from matches."""
    conn = init_db()
    results = match_all_alerts(conn, min_pct, DEFAULT_MIN_ISOLATES, top_n)
    conn.close()
    if not results:
        print("[pipeline] no matches found, nothing to report")
        return None
    return generate_report(results, output_dir, use_llm=use_llm)


def run_full(
    force: bool = False,
    min_pct: float = DEFAULT_RESISTANCE_THRESHOLD,
    top_n: int = DEFAULT_TOP_N,
):
    """Full pipeline: ingest -> match -> report."""
    print("=" * 60)
    print("AMR Intelligence Layer — Full Pipeline")
    print("=" * 60)

    print("\n--- Stage 1: Ingest ---")
    run_ingest(force)

    print("\n--- Stage 2: Match ---")
    matches = run_match(min_pct, top_n)

    if matches:
        print("\n--- Stage 3: Report ---")
        path = generate_report(matches)
        print(f"\nDone. Report at: {path}")
        return path
    else:
        print("\nNo matches to report.")
        return None


def run_stats():
    """Print database statistics."""
    conn = init_db()
    stats = get_stats(conn)
    conn.close()
    print(f"Molecules:          {stats['molecules']}")
    print(f"Resistance records: {stats['resistance_records']}")
    print("By source:")
    for source, count in stats["molecules_by_source"].items():
        print(f"  {source}: {count}")
    return stats

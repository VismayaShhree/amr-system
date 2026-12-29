"""CLI entry point for the Intelligence Layer."""

import argparse
import sys

from .pipeline import run_ingest, run_match, run_report, run_full, run_stats


def main():
    parser = argparse.ArgumentParser(
        description="AMR Intelligence Layer — Phase 1",
        prog="python -m phase_1_intelligence_layer",
    )
    sub = parser.add_subparsers(dest="command", required=True)

    p_ingest = sub.add_parser("ingest", help="Fetch all data sources and store")
    p_ingest.add_argument("--force", action="store_true", help="Ignore cache, re-fetch")

    p_match = sub.add_parser("match", help="Run matching engine")
    p_match.add_argument("--min-pct", type=float, default=50.0, help="Min resistance %% threshold")
    p_match.add_argument("--top-n", type=int, default=20, help="Max candidates per pathogen")

    p_report = sub.add_parser("report", help="Generate alert report")
    p_report.add_argument("--min-pct", type=float, default=50.0)
    p_report.add_argument("--top-n", type=int, default=20)
    p_report.add_argument("--no-llm", action="store_true", help="Structured report without Claude")

    p_run = sub.add_parser("run", help="Full pipeline: ingest + match + report")
    p_run.add_argument("--force", action="store_true")
    p_run.add_argument("--min-pct", type=float, default=50.0)
    p_run.add_argument("--top-n", type=int, default=20)

    sub.add_parser("stats", help="Show database statistics")

    args = parser.parse_args()

    if args.command == "ingest":
        run_ingest(force=args.force)
    elif args.command == "match":
        run_match(min_pct=args.min_pct, top_n=args.top_n)
    elif args.command == "report":
        run_report(min_pct=args.min_pct, top_n=args.top_n, use_llm=not args.no_llm)
    elif args.command == "run":
        run_full(force=args.force, min_pct=args.min_pct, top_n=args.top_n)
    elif args.command == "stats":
        run_stats()


if __name__ == "__main__":
    main()

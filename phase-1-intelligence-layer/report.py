"""Claude-powered alert report generation."""

from __future__ import annotations

import sys
from datetime import datetime
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from common.llm import ask, submit_batch, batch_results, REASON_MODEL, BULK_MODEL

from .config import REPORT_DIR
from .schema import MatchResult
from .match import get_match_type

SYSTEM_PROMPT = """You are an antimicrobial resistance analyst. Given resistance surveillance
data and candidate antimicrobial molecules, produce a concise alert report in Markdown.

For each pathogen-resistance pair:
1. Summarize the resistance situation (country, rate, antibiotic class).
2. List the most promising candidate molecules with their activity data (MIC values, source DB).
3. Distinguish peptides from small molecules.
4. Note caveats about data quality or coverage gaps.

Be specific and data-driven. Use tables where appropriate."""


def generate_report(
    matches: list[MatchResult],
    output_dir: Path = REPORT_DIR,
    use_llm: bool = True,
) -> Path:
    """Generate a Markdown alert report from match results."""
    output_dir.mkdir(parents=True, exist_ok=True)

    if not use_llm:
        report_text = _generate_structured(matches)
    elif len(matches) <= 5:
        report_text = _generate_single(matches)
    else:
        report_text = _generate_batch(matches)

    ts = datetime.now().strftime("%Y%m%d_%H%M%S")
    out_path = output_dir / f"alert_{ts}.md"
    out_path.write_text(report_text, encoding="utf-8")
    print(f"[report] saved to {out_path}")
    return out_path


def _generate_single(matches: list[MatchResult]) -> str:
    prompt = _build_prompt(matches)
    return ask(prompt, system=SYSTEM_PROMPT, model=REASON_MODEL, max_tokens=4096)


def _generate_batch(matches: list[MatchResult]) -> str:
    # Split into chunks of 3 pathogens each
    chunks = []
    for i in range(0, len(matches), 3):
        chunk = matches[i : i + 3]
        chunks.append((f"alert_{i}", _build_prompt(chunk)))

    batch_id = submit_batch(chunks, system=SYSTEM_PROMPT, model=BULK_MODEL, max_tokens=4096)
    print(f"[report] batch submitted: {batch_id}")
    print("[report] batch API processes within 24h. Use `batch_results(batch_id)` to check.")

    # Try to get results immediately (unlikely for batch, but check)
    results = batch_results(batch_id)
    if results:
        sections = [results[k] for k in sorted(results.keys())]
        return "\n\n---\n\n".join(sections)

    return (
        f"# AMR Alert Report\n\n"
        f"*Generated: {datetime.now().isoformat()}*\n\n"
        f"Batch job submitted: `{batch_id}`\n\n"
        f"The report covers {len(matches)} pathogen alerts. "
        f"Results will be available within 24 hours.\n\n"
        f"Run: `python -c \"from common.llm import batch_results; print(batch_results('{batch_id}'))\"`"
    )


def _build_prompt(matches: list[MatchResult]) -> str:
    sections = []
    for m in matches:
        r = m.resistance
        section = (
            f"## Pathogen: {r.pathogen}\n"
            f"- Country: {r.country}\n"
            f"- Year: {r.year}\n"
            f"- Specimen: {r.specimen}\n"
            f"- Antibiotic class: {r.antibiotic}\n"
            f"- Resistance: {r.percent_resistant:.1f}% "
            f"({r.resistant_count}/{r.total_isolates} isolates)\n\n"
            f"### Candidate molecules ({len(m.candidates)} found):\n"
        )
        for c in m.candidates[:10]:
            mic_str = ""
            for act in c.activity_data[:3]:
                mic_str += f" MIC={act['mic_value']}{act.get('mic_unit', '')}"
            section += (
                f"- **{c.name}** [{c.source}] ({c.mol_type})"
                f"{mic_str}\n"
            )
            if c.sequence:
                section += f"  Sequence: {c.sequence[:50]}{'...' if len(c.sequence) > 50 else ''}\n"
        sections.append(section)

    return (
        "Generate an AMR alert report for the following resistance data "
        "and candidate molecules:\n\n" + "\n\n".join(sections)
    )


def _generate_structured(matches: list[MatchResult]) -> str:
    """Structured report without LLM — data tables only."""
    lines = [
        "# AMR Alert Report",
        "",
        f"*Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}*",
        "",
        f"**{len(matches)} high-resistance pathogens** matched against "
        f"candidate antimicrobial molecules.",
        "",
    ]
    for m in matches:
        lines.append(f"## {m.pathogen}")
        lines.append("")

        # Resistance summary table
        lines.append("### Resistance profile")
        lines.append("")
        lines.append("| Antibiotic | Drug class | Resistance | Isolates | Countries | Years |")
        lines.append("|------------|-----------|-----------|----------|-----------|-------|")
        excluded_classes = set()
        for a in m.alerts:
            excluded_classes.add(a.drug_class)
            countries_str = ", ".join(a.top_countries[:3])
            if a.country_count > 3:
                countries_str += f" +{a.country_count - 3}"
            lines.append(
                f"| {a.antibiotic} | {a.drug_class} | {a.weighted_pct:.1f}% "
                f"| {a.total_isolates:,} | {a.country_count} ({countries_str}) "
                f"| {a.year_range} |"
            )
        lines.append("")
        lines.append(f"**Drug classes excluded from candidates**: {', '.join(sorted(excluded_classes))}")
        lines.append("")

        # Peptide candidates
        lines.append(f"### Peptide candidates ({len(m.peptides)})")
        lines.append("")
        if m.peptides:
            lines.append("| # | Name | Source | Match | Sequence |")
            lines.append("|---|------|--------|-------|----------|")
            for i, c in enumerate(m.peptides[:10], 1):
                seq = ""
                if c.sequence:
                    seq = f"`{c.sequence[:40]}{'...' if len(c.sequence) > 40 else ''}`"
                mt = get_match_type(c, m.pathogen)
                lines.append(f"| {i} | {c.name} | {c.source} | {mt} | {seq} |")
        else:
            lines.append("None found.")
        lines.append("")

        # Small molecule candidates
        lines.append(f"### Small molecule candidates ({len(m.small_molecules)})")
        lines.append("")
        if m.small_molecules:
            lines.append("| # | Name | Match | MIC (ug/mL) | Tested on | SMILES | Approved |")
            lines.append("|---|------|-------|-------------|-----------|--------|----------|")
            for i, c in enumerate(m.small_molecules[:10], 1):
                mic_str = ""
                strain = "unknown"
                for act in c.activity_data[:1]:
                    mic_str = act["mic_value"]
                    strain = act.get("strain_type", "unknown")
                smiles = ""
                if c.smiles:
                    smiles = f"`{c.smiles[:35]}{'...' if len(c.smiles) > 35 else ''}`"
                approved = "Yes" if c.max_phase and c.max_phase >= 4 else "No"
                mt = get_match_type(c, m.pathogen)
                lines.append(f"| {i} | {c.name} | {mt} | {mic_str} | {strain} | {smiles} | {approved} |")
        else:
            lines.append("None found.")
        lines.append("")

    return "\n".join(lines)

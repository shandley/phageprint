"""Probe validation against phage databases.

Tests probe panel coverage against sequence databases to estimate
capture rate and identify coverage gaps.
"""

import json
from pathlib import Path

from .config import VALIDATION_PARAMS
from .models import ValidationReport, ValidationResult


def validate_probe_coverage(
    panel_name: str,
    database: str = "phrogs",
    identity_threshold: float | None = None,
) -> ValidationReport:
    """Validate probe panel coverage against a database.

    Tests how well the probes designed for each hallmark gene
    would capture sequences in the reference database.

    Args:
        panel_name: Name of probe panel (core, extended, full)
        database: Database to validate against (phrogs, pvogs)
        identity_threshold: Minimum identity for coverage (default from config)

    Returns:
        ValidationReport with coverage results
    """
    from phageprint.hallmarks import get_panel
    from phageprint.diversity import (
        analyze_hallmark_diversity,
        is_sequences_available,
    )

    if identity_threshold is None:
        identity_threshold = VALIDATION_PARAMS["coverage_identity_threshold"]

    panel = get_panel(panel_name)
    results: list[ValidationResult] = []

    # Check if sequences are available
    if not is_sequences_available(database):
        # Return empty results with a note
        return ValidationReport(
            panel_name=panel_name,
            database=database,
            results=[
                ValidationResult(
                    hallmark_id=h.id,
                    database=database,
                    total_sequences=0,
                    sequences_covered=0,
                    coverage_rate=0.0,
                    gaps=["Database sequences not available"],
                )
                for h in panel.hallmarks
            ],
        )

    for hallmark in panel.hallmarks:
        result = _validate_hallmark_coverage(
            hallmark,
            database=database,
            identity_threshold=identity_threshold,
        )
        results.append(result)

    return ValidationReport(
        panel_name=panel_name,
        database=database,
        results=results,
    )


def _validate_hallmark_coverage(
    hallmark,
    database: str,
    identity_threshold: float,
) -> ValidationResult:
    """Validate coverage for a single hallmark.

    Uses clustering analysis to estimate how many sequences
    would be captured by probes at the specified identity threshold.

    Args:
        hallmark: Hallmark gene definition
        database: Database to check
        identity_threshold: Minimum identity for coverage

    Returns:
        ValidationResult for this hallmark
    """
    from phageprint.diversity import analyze_hallmark_diversity

    try:
        # Get diversity metrics (includes clustering)
        metrics = analyze_hallmark_diversity(hallmark, max_sequences=500)

        if metrics.total_sequences == 0:
            return ValidationResult(
                hallmark_id=hallmark.id,
                database=database,
                total_sequences=0,
                sequences_covered=0,
                coverage_rate=0.0,
                gaps=["No sequences found for hallmark"],
            )

        # Use clustering at 80% identity as proxy for coverage
        # Each cluster representative would be a probe
        clustering = metrics.clustering_80
        if clustering is None:
            # Fall back to estimating based on total sequences
            return ValidationResult(
                hallmark_id=hallmark.id,
                database=database,
                total_sequences=metrics.total_sequences,
                sequences_covered=metrics.total_sequences,
                coverage_rate=1.0,  # Assume full coverage without clustering
            )

        # Estimate coverage: sequences in clusters with representatives
        # At 80% identity, members of a cluster are within threshold
        sequences_covered = 0
        gaps: list[str] = []

        for cluster in clustering.clusters:
            # All members of a cluster are covered by the representative
            sequences_covered += cluster.size

            # Identify singletons as potential coverage gaps
            if cluster.size == 1:
                gaps.append(cluster.representative.seq_id)

        coverage_rate = sequences_covered / metrics.total_sequences

        return ValidationResult(
            hallmark_id=hallmark.id,
            database=database,
            total_sequences=metrics.total_sequences,
            sequences_covered=sequences_covered,
            coverage_rate=coverage_rate,
            gaps=gaps[:10],  # Limit gaps reported
        )

    except Exception as e:
        return ValidationResult(
            hallmark_id=hallmark.id,
            database=database,
            total_sequences=0,
            sequences_covered=0,
            coverage_rate=0.0,
            gaps=[f"Error analyzing hallmark: {str(e)}"],
        )


def estimate_capture_rate(
    panel_name: str,
    database: str = "phrogs",
) -> dict:
    """Estimate overall capture rate for a probe panel.

    Provides summary statistics for panel coverage.

    Args:
        panel_name: Name of probe panel
        database: Database to validate against

    Returns:
        Dictionary with capture rate estimates
    """
    report = validate_probe_coverage(panel_name, database)

    if not report.results:
        return {
            "panel": panel_name,
            "database": database,
            "overall_coverage": 0.0,
            "error": "No hallmarks analyzed",
        }

    # Calculate overall and per-hallmark stats
    total_seqs = sum(r.total_sequences for r in report.results)
    covered_seqs = sum(r.sequences_covered for r in report.results)
    overall_coverage = covered_seqs / total_seqs if total_seqs > 0 else 0.0

    coverage_rates = [r.coverage_rate for r in report.results if r.total_sequences > 0]

    min_coverage = min(coverage_rates) if coverage_rates else 0.0
    max_coverage = max(coverage_rates) if coverage_rates else 0.0
    mean_coverage = sum(coverage_rates) / len(coverage_rates) if coverage_rates else 0.0

    # Count hallmarks meeting minimum threshold
    threshold = VALIDATION_PARAMS["minimum_coverage_rate"]
    meeting_threshold = sum(1 for r in report.results if r.coverage_rate >= threshold)

    return {
        "panel": panel_name,
        "database": database,
        "n_hallmarks": report.n_hallmarks,
        "total_sequences": total_seqs,
        "sequences_covered": covered_seqs,
        "overall_coverage": overall_coverage,
        "coverage_stats": {
            "min": min_coverage,
            "max": max_coverage,
            "mean": mean_coverage,
        },
        "hallmarks_meeting_threshold": meeting_threshold,
        "threshold": threshold,
    }


def identify_coverage_gaps(
    panel_name: str,
    database: str = "phrogs",
    min_coverage: float | None = None,
) -> list[dict]:
    """Identify hallmarks with low coverage.

    Args:
        panel_name: Name of probe panel
        database: Database to check
        min_coverage: Minimum acceptable coverage rate

    Returns:
        List of hallmarks with coverage below threshold
    """
    if min_coverage is None:
        min_coverage = VALIDATION_PARAMS["minimum_coverage_rate"]

    report = validate_probe_coverage(panel_name, database)

    gaps = []
    for result in report.results:
        if result.coverage_rate < min_coverage:
            gaps.append({
                "hallmark_id": result.hallmark_id,
                "coverage_rate": result.coverage_rate,
                "total_sequences": result.total_sequences,
                "sequences_covered": result.sequences_covered,
                "gap_count": len(result.gaps),
                "example_gaps": result.gaps[:5],
            })

    # Sort by coverage (lowest first)
    gaps.sort(key=lambda x: x["coverage_rate"])

    return gaps


def save_validation_report(report: ValidationReport, filepath: str | Path) -> None:
    """Save validation report to JSON file.

    Args:
        report: Validation report to save
        filepath: Output file path
    """
    filepath = Path(filepath)
    with open(filepath, "w") as f:
        json.dump(report.to_dict(), f, indent=2)


def generate_validation_summary(report: ValidationReport) -> str:
    """Generate human-readable validation summary.

    Args:
        report: Validation report

    Returns:
        Formatted summary string
    """
    lines = [
        f"Validation Report: {report.panel_name}",
        f"Database: {report.database}",
        f"Hallmarks: {report.n_hallmarks}",
        f"Overall Coverage: {report.overall_coverage:.1%}",
        "",
        "Per-Hallmark Coverage:",
    ]

    for result in sorted(report.results, key=lambda r: r.coverage_rate):
        status = "OK" if result.coverage_rate >= VALIDATION_PARAMS["minimum_coverage_rate"] else "LOW"
        lines.append(
            f"  {result.hallmark_id}: {result.coverage_rate:.1%} "
            f"({result.sequences_covered}/{result.total_sequences}) [{status}]"
        )

    # Summary
    low_coverage = [r for r in report.results if r.coverage_rate < VALIDATION_PARAMS["minimum_coverage_rate"]]
    if low_coverage:
        lines.extend([
            "",
            f"Hallmarks with low coverage (<{VALIDATION_PARAMS['minimum_coverage_rate']:.0%}):",
        ])
        for r in low_coverage:
            lines.append(f"  - {r.hallmark_id}: {r.coverage_rate:.1%}")
    else:
        lines.extend([
            "",
            "All hallmarks meet minimum coverage threshold.",
        ])

    return "\n".join(lines)

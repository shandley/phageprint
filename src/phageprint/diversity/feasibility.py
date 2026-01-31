"""Feasibility assessment for primer vs probe design.

This module assesses whether degenerate primers or hybridization probes
are more appropriate for capturing each hallmark gene family based on
sequence diversity and conservation.
"""

from pathlib import Path

from phageprint.hallmarks import (
    ALL_HALLMARKS,
    HallmarkGene,
    HallmarkPanel,
    get_hallmark,
    get_panel,
)

from .clustering import cluster_at_multiple_thresholds, cluster_sequences
from .conservation import analyze_conservation
from .models import (
    ClusteringResult,
    ConservationAnalysis,
    DiversityMetrics,
    DiversityReport,
    FeasibilityAssessment,
    FeasibilityRating,
)
from .sequences import get_sequences_for_hallmark, sequence_stats


def analyze_hallmark_diversity(
    hallmark: HallmarkGene | str,
    data_dir: Path | None = None,
    max_sequences: int = 500,
) -> DiversityMetrics:
    """Analyze diversity for a single hallmark gene.

    Args:
        hallmark: HallmarkGene object or hallmark ID
        data_dir: Optional custom data directory
        max_sequences: Maximum sequences to analyze

    Returns:
        DiversityMetrics object
    """
    if isinstance(hallmark, str):
        hallmark_obj = get_hallmark(hallmark)
        if hallmark_obj is None:
            return DiversityMetrics(hallmark_id=hallmark, total_sequences=0)
        hallmark = hallmark_obj

    # Get sequences
    sequences = get_sequences_for_hallmark(hallmark, data_dir, max_sequences)

    if not sequences:
        return DiversityMetrics(
            hallmark_id=hallmark.id,
            total_sequences=0,
        )

    # Calculate sequence stats
    stats = sequence_stats(sequences)

    # Cluster at multiple thresholds
    clustering_results = cluster_at_multiple_thresholds(
        sequences,
        thresholds=[0.7, 0.8, 0.9],
        hallmark_id=hallmark.id,
    )

    # Conservation analysis (on a subset for speed)
    conservation = None
    if len(sequences) <= 100:
        conservation = analyze_conservation(sequences, hallmark.id)

    return DiversityMetrics(
        hallmark_id=hallmark.id,
        total_sequences=len(sequences),
        clustering_70=clustering_results.get(0.7),
        clustering_80=clustering_results.get(0.8),
        clustering_90=clustering_results.get(0.9),
        conservation=conservation,
        avg_sequence_length=stats["avg_length"],
        length_std=stats["std_length"],
    )


def assess_feasibility(
    metrics: DiversityMetrics,
) -> FeasibilityAssessment:
    """Assess primer/probe feasibility based on diversity metrics.

    Decision criteria:
    - Excellent: ≤3 clusters at 80% identity, good conservation
    - Good: ≤10 clusters at 80%, can use degenerate primers
    - Moderate: ≤30 clusters at 80%, multiple primer sets needed
    - Difficult: >30 clusters at 80%, probes recommended
    - Not feasible: >100 clusters or very high diversity

    Args:
        metrics: DiversityMetrics object

    Returns:
        FeasibilityAssessment object
    """
    hallmark_id = metrics.hallmark_id

    # Handle case with no sequences
    if metrics.total_sequences == 0:
        return FeasibilityAssessment(
            hallmark_id=hallmark_id,
            rating=FeasibilityRating.NOT_FEASIBLE,
            primer_feasible=False,
            num_primer_sets=0,
            probe_recommended=False,
            num_probes_estimated=0,
            rationale="No sequences available for analysis",
            metrics=metrics,
        )

    # Get clustering at 80% identity (primary criterion)
    clustering_80 = metrics.clustering_80
    if clustering_80 is None:
        # Fall back to simple assessment
        return _simple_assessment(metrics)

    num_clusters = clustering_80.num_clusters
    compression = clustering_80.compression_ratio

    # Assess based on cluster count and compression
    if num_clusters <= 3 and compression < 0.1:
        rating = FeasibilityRating.EXCELLENT
        primer_feasible = True
        num_primer_sets = 1
        probe_recommended = False
        num_probes = 0
        rationale = (
            f"Highly conserved: only {num_clusters} clusters at 80% identity. "
            "Single primer pair likely sufficient."
        )

    elif num_clusters <= 10 and compression < 0.2:
        rating = FeasibilityRating.GOOD
        primer_feasible = True
        num_primer_sets = max(1, num_clusters // 3)
        probe_recommended = False
        num_probes = 0
        rationale = (
            f"Moderately conserved: {num_clusters} clusters at 80% identity. "
            f"Degenerate primers feasible ({num_primer_sets} set(s) recommended)."
        )

    elif num_clusters <= 30 and compression < 0.4:
        rating = FeasibilityRating.MODERATE
        primer_feasible = True
        num_primer_sets = max(2, num_clusters // 5)
        probe_recommended = True  # Probes might be better
        num_probes = num_clusters
        rationale = (
            f"Moderate diversity: {num_clusters} clusters at 80% identity. "
            f"Multiple primer sets ({num_primer_sets}) or {num_probes} probes recommended."
        )

    elif num_clusters <= 100:
        rating = FeasibilityRating.DIFFICULT
        primer_feasible = False
        num_primer_sets = 0
        probe_recommended = True
        num_probes = num_clusters
        rationale = (
            f"High diversity: {num_clusters} clusters at 80% identity. "
            f"Probes recommended ({num_probes} probes estimated)."
        )

    else:
        rating = FeasibilityRating.NOT_FEASIBLE
        primer_feasible = False
        num_primer_sets = 0
        probe_recommended = False
        num_probes = 0
        rationale = (
            f"Very high diversity: {num_clusters} clusters at 80% identity. "
            "May not be suitable as a hallmark marker."
        )

    # Adjust based on conservation analysis if available
    if metrics.conservation:
        conserved_regions = metrics.conservation.num_conserved_regions
        if conserved_regions >= 2 and rating == FeasibilityRating.MODERATE:
            # Upgrade if good conserved regions exist
            rationale += f" Note: {conserved_regions} conserved regions found."

    return FeasibilityAssessment(
        hallmark_id=hallmark_id,
        rating=rating,
        primer_feasible=primer_feasible,
        num_primer_sets=num_primer_sets,
        probe_recommended=probe_recommended,
        num_probes_estimated=num_probes,
        rationale=rationale,
        metrics=metrics,
    )


def _simple_assessment(metrics: DiversityMetrics) -> FeasibilityAssessment:
    """Simple assessment when clustering data is unavailable.

    Args:
        metrics: DiversityMetrics object

    Returns:
        FeasibilityAssessment object
    """
    # Use sequence count as a rough proxy
    num_seqs = metrics.total_sequences

    if num_seqs <= 10:
        rating = FeasibilityRating.EXCELLENT
        primer_feasible = True
        num_primers = 1
        probe_recommended = False
        num_probes = 0
        rationale = f"Few sequences ({num_seqs}) suggest low diversity."

    elif num_seqs <= 50:
        rating = FeasibilityRating.GOOD
        primer_feasible = True
        num_primers = 2
        probe_recommended = False
        num_probes = 0
        rationale = f"Moderate sequence count ({num_seqs}). Clustering needed for precise assessment."

    else:
        rating = FeasibilityRating.MODERATE
        primer_feasible = True
        num_primers = 5
        probe_recommended = True
        num_probes = num_seqs // 10
        rationale = f"Many sequences ({num_seqs}). Detailed clustering analysis recommended."

    return FeasibilityAssessment(
        hallmark_id=metrics.hallmark_id,
        rating=rating,
        primer_feasible=primer_feasible,
        num_primer_sets=num_primers,
        probe_recommended=probe_recommended,
        num_probes_estimated=num_probes,
        rationale=rationale,
        metrics=metrics,
    )


def assess_panel_feasibility(
    panel: HallmarkPanel | str = "extended",
    data_dir: Path | None = None,
    max_sequences_per_hallmark: int = 200,
) -> DiversityReport:
    """Assess feasibility for an entire hallmark panel.

    Args:
        panel: HallmarkPanel object or panel name
        data_dir: Optional custom data directory
        max_sequences_per_hallmark: Max sequences per hallmark

    Returns:
        DiversityReport object
    """
    if isinstance(panel, str):
        panel = get_panel(panel)

    assessments: list[FeasibilityAssessment] = []

    for hallmark in panel.hallmarks:
        metrics = analyze_hallmark_diversity(
            hallmark,
            data_dir,
            max_sequences_per_hallmark,
        )
        assessment = assess_feasibility(metrics)
        assessments.append(assessment)

    return DiversityReport(
        panel_name=panel.name,
        assessments=assessments,
    )


def generate_feasibility_summary(report: DiversityReport) -> dict:
    """Generate a summary of feasibility assessments.

    Args:
        report: DiversityReport object

    Returns:
        Dictionary with summary statistics
    """
    by_rating = report.by_rating()

    return {
        "panel_name": report.panel_name,
        "total_hallmarks": report.total_hallmarks,
        "primer_feasible": report.primer_feasible_count,
        "probe_recommended": report.probe_recommended_count,
        "total_primers_needed": report.total_primers_needed,
        "total_probes_needed": report.total_probes_needed,
        "by_rating": {r.value: c for r, c in by_rating.items()},
        "recommendation": _generate_recommendation(report),
    }


def _generate_recommendation(report: DiversityReport) -> str:
    """Generate an overall recommendation based on the report.

    Args:
        report: DiversityReport object

    Returns:
        Recommendation string
    """
    primer_pct = report.primer_feasible_count / report.total_hallmarks * 100
    probe_pct = report.probe_recommended_count / report.total_hallmarks * 100

    if primer_pct >= 80:
        return (
            f"PCR-first approach recommended. {primer_pct:.0f}% of hallmarks "
            f"are feasible for degenerate primers ({report.total_primers_needed} primer sets total)."
        )
    elif primer_pct >= 50:
        return (
            f"Hybrid approach recommended. {primer_pct:.0f}% can use primers, "
            f"{probe_pct:.0f}% need probes. Consider a mixed panel."
        )
    else:
        return (
            f"Probe-based approach recommended. Only {primer_pct:.0f}% feasible for primers. "
            f"~{report.total_probes_needed} probes would be needed for full coverage."
        )

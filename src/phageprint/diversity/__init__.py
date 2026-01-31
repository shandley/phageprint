"""Sequence diversity analysis for hallmark gene families.

Tools for:
    - Sequence clustering at various identity thresholds
    - Conservation scoring across alignments
    - Identifying conserved regions for primer/probe design
    - Assessing feasibility of degenerate primers vs probes

Usage:
    >>> from phageprint.diversity import analyze_hallmark_diversity, assess_feasibility
    >>>
    >>> # Analyze a single hallmark
    >>> metrics = analyze_hallmark_diversity("TerL")
    >>> assessment = assess_feasibility(metrics)
    >>> print(assessment.summary())
    >>>
    >>> # Assess entire panel
    >>> from phageprint.diversity import assess_panel_feasibility
    >>> report = assess_panel_feasibility("core")
"""

# Models
from .models import (
    ClusteringResult,
    ConservationAnalysis,
    ConservedRegion,
    DiversityMetrics,
    DiversityReport,
    FeasibilityAssessment,
    FeasibilityRating,
    SequenceCluster,
    SequenceRecord,
)

# Sequence handling
from .sequences import (
    fetch_sequences_needed,
    get_phrogs_fasta_path,
    get_sequences_for_family,
    get_sequences_for_hallmark,
    is_sequences_available,
    load_phrogs_sequences,
    sequence_stats,
    write_fasta,
)

# Clustering
from .clustering import (
    cluster_at_multiple_thresholds,
    cluster_sequences,
)

# Conservation
from .conservation import (
    align_sequences,
    analyze_conservation,
    calculate_position_conservation,
    conservation_summary,
    find_conserved_regions,
)

# Feasibility
from .feasibility import (
    analyze_hallmark_diversity,
    assess_feasibility,
    assess_panel_feasibility,
    generate_feasibility_summary,
)

__all__ = [
    # Models
    "ClusteringResult",
    "ConservationAnalysis",
    "ConservedRegion",
    "DiversityMetrics",
    "DiversityReport",
    "FeasibilityAssessment",
    "FeasibilityRating",
    "SequenceCluster",
    "SequenceRecord",
    # Sequences
    "fetch_sequences_needed",
    "get_phrogs_fasta_path",
    "get_sequences_for_family",
    "get_sequences_for_hallmark",
    "is_sequences_available",
    "load_phrogs_sequences",
    "sequence_stats",
    "write_fasta",
    # Clustering
    "cluster_at_multiple_thresholds",
    "cluster_sequences",
    # Conservation
    "align_sequences",
    "analyze_conservation",
    "calculate_position_conservation",
    "conservation_summary",
    "find_conserved_regions",
    # Feasibility
    "analyze_hallmark_diversity",
    "assess_feasibility",
    "assess_panel_feasibility",
    "generate_feasibility_summary",
]

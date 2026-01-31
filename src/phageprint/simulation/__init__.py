"""Simulation study module for phage dysbiosis detection power analysis.

This module provides tools to answer: "How many hallmark markers are needed
to reliably detect phage dysbiosis?"

Key Components:
    - Power Analysis: Monte Carlo simulation for minimum marker determination
    - Community Generation: Synthetic phage community profiles
    - Detection Methods: Statistical tests for dysbiosis detection
    - Validation: Probe coverage testing against databases

Example Usage:
    >>> from phageprint.simulation import (
    ...     SimulationConfig,
    ...     run_power_study,
    ...     generate_study_cohort,
    ...     DysbiosisType,
    ...     DetectionMethod,
    ... )
    >>>
    >>> # Quick power study
    >>> from phageprint.simulation import run_quick_power_study
    >>> report = run_quick_power_study(random_seed=42)
    >>> print(f"Power at 50 markers: {report.filter_results(n_markers=50)[0].power:.2%}")
    >>>
    >>> # Generate synthetic community
    >>> cohort = generate_study_cohort(
    ...     n_healthy=20,
    ...     n_dysbiotic=20,
    ...     n_markers=50,
    ...     dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
    ...     effect_size=0.5,
    ... )
    >>> print(f"Healthy Shannon: {cohort.healthy_samples[0].shannon_diversity():.2f}")

CLI Commands:
    phageprint simulation power --markers 10,25,50,100 --iterations 1000
    phageprint simulation community --samples 100 --markers 50
    phageprint simulation validate --panel core --database phrogs
"""

# Data models
from .models import (
    CommunityProfile,
    Cohort,
    DetectionMethod,
    DetectionResult,
    DysbiosisType,
    MarkerGroup,
    PowerReport,
    PowerResult,
    SimulationConfig,
    ValidationReport,
    ValidationResult,
)

# Configuration
from .config import (
    DEFAULT_ALPHA,
    DEFAULT_EFFECT_SIZES,
    DEFAULT_MARKER_COUNTS,
    DEFAULT_SAMPLE_SIZES,
    POWER_TARGET_MINIMUM,
    COMMUNITY_PARAMS,
    DYSBIOSIS_PARAMS,
    MARKER_GROUP_COMPOSITION,
)

# Community generation
from .community import (
    generate_marker_ids,
    generate_healthy_community,
    apply_dysbiosis,
    generate_study_cohort,
    subsample_markers,
    export_cohort_tsv,
    calculate_cohort_diversity_stats,
)

# Detection methods
from .detection import (
    detect_dysbiosis,
    detect_permanova,
    detect_univariate_ttest,
    detect_ecological_index,
    detect_random_forest,
    calculate_bray_curtis_matrix,
    calculate_effect_size,
)

# Power analysis
from .power import (
    run_single_iteration,
    calculate_power,
    run_power_study,
    run_quick_power_study,
    save_power_report,
    load_power_report,
    generate_power_table,
    find_minimum_markers,
    summarize_power_report,
)

# Validation
from .validation import (
    validate_probe_coverage,
    estimate_capture_rate,
    identify_coverage_gaps,
    save_validation_report,
    generate_validation_summary,
)

__all__ = [
    # Models
    "CommunityProfile",
    "Cohort",
    "DetectionMethod",
    "DetectionResult",
    "DysbiosisType",
    "MarkerGroup",
    "PowerReport",
    "PowerResult",
    "SimulationConfig",
    "ValidationReport",
    "ValidationResult",
    # Config
    "DEFAULT_ALPHA",
    "DEFAULT_EFFECT_SIZES",
    "DEFAULT_MARKER_COUNTS",
    "DEFAULT_SAMPLE_SIZES",
    "POWER_TARGET_MINIMUM",
    "COMMUNITY_PARAMS",
    "DYSBIOSIS_PARAMS",
    "MARKER_GROUP_COMPOSITION",
    # Community
    "generate_marker_ids",
    "generate_healthy_community",
    "apply_dysbiosis",
    "generate_study_cohort",
    "subsample_markers",
    "export_cohort_tsv",
    "calculate_cohort_diversity_stats",
    # Detection
    "detect_dysbiosis",
    "detect_permanova",
    "detect_univariate_ttest",
    "detect_ecological_index",
    "detect_random_forest",
    "calculate_bray_curtis_matrix",
    "calculate_effect_size",
    # Power
    "run_single_iteration",
    "calculate_power",
    "run_power_study",
    "run_quick_power_study",
    "save_power_report",
    "load_power_report",
    "generate_power_table",
    "find_minimum_markers",
    "summarize_power_report",
    # Validation
    "validate_probe_coverage",
    "estimate_capture_rate",
    "identify_coverage_gaps",
    "save_validation_report",
    "generate_validation_summary",
]

"""Configuration constants for simulation module.

Default parameters based on phage ecology literature and
typical microbiome study designs.
"""

from .models import MarkerGroup

# Default effect sizes (Cohen's d)
# Small (0.2): Subtle dysbiosis, e.g., early-stage shifts
# Medium (0.5): Moderate dysbiosis, typical disease-associated changes
# Large (0.8): Strong dysbiosis, e.g., severe antibiotic disruption
DEFAULT_EFFECT_SIZES = [0.2, 0.5, 0.8]

# Default marker counts to evaluate
# 10: Minimal panel (proof-of-concept)
# 25: Small targeted panel
# 50: Core panel size (our target)
# 100: Extended panel
# 250-1000: Large panels (hybridization probes)
DEFAULT_MARKER_COUNTS = [10, 25, 50, 100, 250, 500, 1000]

# Default sample sizes per group
# 10: Pilot study
# 20: Small study
# 50: Medium study
# 100: Large study
DEFAULT_SAMPLE_SIZES = [10, 20, 50, 100]

# Target power thresholds
POWER_TARGET_MINIMUM = 0.80  # Standard threshold
POWER_TARGET_HIGH = 0.90  # High-confidence threshold

# Significance levels
DEFAULT_ALPHA = 0.05

# Community generation parameters
COMMUNITY_PARAMS = {
    # Log-normal distribution parameters for healthy communities
    "lognormal_mean": 1.0,  # Mean of underlying normal
    "lognormal_sigma": 1.5,  # Std of underlying normal (higher = more uneven)
    # Prevalence parameters
    "prevalence_base": 0.7,  # Fraction of markers typically present
    "prevalence_std": 0.15,  # Variation in prevalence across markers
    # Read depth simulation (for count data)
    "sequencing_depth_mean": 10000,  # Mean total reads
    "sequencing_depth_std": 3000,  # Read depth variation
    # Zero-inflation (detection limit)
    "zero_inflation_rate": 0.1,  # Fraction of zeros from detection limit
}

# Marker group composition for realistic community structure
# Based on gut phageome literature (Shkoporov & Hill 2019)
MARKER_GROUP_COMPOSITION = {
    MarkerGroup.CRASS: 0.30,  # crAss-like most abundant
    MarkerGroup.CAUDOVIRICETES: 0.35,  # Tailed phages diverse
    MarkerGroup.MICROVIRIDAE: 0.15,  # Common ssDNA
    MarkerGroup.INOVIRIDAE: 0.10,  # Filamentous
    MarkerGroup.TEMPERATE: 0.10,  # Prophage markers
}

# Dysbiosis parameters by type
DYSBIOSIS_PARAMS = {
    "alpha_diversity": {
        # Shannon diversity reduction
        # Effect size maps to diversity reduction factor
        # d=0.5 -> ~20% diversity reduction
        "diversity_reduction_per_d": 0.4,
        "evenness_reduction_per_d": 0.3,
    },
    "beta_diversity": {
        # Bray-Curtis dissimilarity shift
        # Effect size maps to community composition shift
        "shift_fraction_per_d": 0.5,  # Fraction of community altered
        "noise_factor": 0.1,  # Individual variation
    },
    "group_depletion": {
        # Targeted group loss (e.g., crAss depletion)
        "depleted_group": MarkerGroup.CRASS,
        "depletion_factor_per_d": 0.6,  # Abundance reduction per d
        "spillover_rate": 0.2,  # Compensation in other groups
    },
    "combined": {
        # Multiple effects
        "alpha_weight": 0.5,
        "beta_weight": 0.3,
        "depletion_weight": 0.2,
    },
}

# PERMANOVA parameters
PERMANOVA_PARAMS = {
    "n_permutations": 999,  # Standard number
    "n_permutations_quick": 99,  # For quick runs
}

# Random Forest parameters
RF_PARAMS = {
    "n_estimators": 100,
    "max_depth": None,
    "min_samples_split": 5,
    "n_permutations": 100,  # Permutation test iterations
}

# Validation parameters
VALIDATION_PARAMS = {
    # Identity threshold for considering a sequence "covered"
    "coverage_identity_threshold": 0.8,
    # Minimum coverage for probe to be considered effective
    "minimum_coverage_rate": 0.7,
}

# Output formatting
POWER_TABLE_COLUMNS = [
    "Markers",
    "N/group",
    "Effect",
    "Method",
    "Power",
    "95% CI",
]

# Quick run parameters (for development/testing)
QUICK_RUN_PARAMS = {
    "n_iterations": 100,
    "marker_counts": [25, 50, 100],
    "sample_sizes": [20],
    "effect_sizes": [0.5],
}

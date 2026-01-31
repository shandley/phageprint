"""Synthetic phage community generation.

Generates realistic phage community profiles for power analysis simulations.
Communities follow log-normal abundance distributions typical of microbiomes.
"""

import math
import random
from typing import Callable

import numpy as np

from .config import (
    COMMUNITY_PARAMS,
    DYSBIOSIS_PARAMS,
    MARKER_GROUP_COMPOSITION,
)
from .models import (
    Cohort,
    CommunityProfile,
    DysbiosisType,
    MarkerGroup,
)


def generate_marker_ids(
    n_markers: int,
    prefix: str = "marker",
    with_groups: bool = True,
) -> tuple[list[str], dict[str, MarkerGroup]]:
    """Generate marker IDs with optional group assignments.

    Args:
        n_markers: Number of markers to generate
        prefix: Prefix for marker IDs
        with_groups: Whether to assign markers to groups

    Returns:
        Tuple of (marker_ids, marker_to_group mapping)
    """
    marker_ids = [f"{prefix}_{i:04d}" for i in range(n_markers)]

    if not with_groups:
        return marker_ids, {}

    # Assign markers to groups based on composition
    marker_groups: dict[str, MarkerGroup] = {}
    groups = list(MARKER_GROUP_COMPOSITION.keys())
    weights = list(MARKER_GROUP_COMPOSITION.values())

    for marker_id in marker_ids:
        group = random.choices(groups, weights=weights)[0]
        marker_groups[marker_id] = group

    return marker_ids, marker_groups


def generate_healthy_community(
    sample_id: str,
    marker_ids: list[str],
    marker_groups: dict[str, MarkerGroup] | None = None,
    rng: np.random.Generator | None = None,
) -> CommunityProfile:
    """Generate a single healthy community profile.

    Uses log-normal distribution for abundances with prevalence filtering.

    Args:
        sample_id: Unique sample identifier
        marker_ids: List of marker IDs
        marker_groups: Optional marker-to-group mapping for structured generation
        rng: Random number generator for reproducibility

    Returns:
        CommunityProfile with healthy state
    """
    if rng is None:
        rng = np.random.default_rng()

    params = COMMUNITY_PARAMS

    # Generate base abundances from log-normal distribution
    log_abundances = rng.normal(
        params["lognormal_mean"],
        params["lognormal_sigma"],
        size=len(marker_ids),
    )
    abundances_raw = np.exp(log_abundances)

    # Apply prevalence filtering (some markers not detected)
    prevalence = params["prevalence_base"] + rng.normal(
        0, params["prevalence_std"], size=len(marker_ids)
    )
    prevalence = np.clip(prevalence, 0.0, 1.0)

    # Zero out markers that are not present
    presence = rng.random(size=len(marker_ids)) < prevalence
    abundances_raw = abundances_raw * presence

    # Additional zero-inflation (detection limit)
    zero_mask = rng.random(size=len(marker_ids)) > params["zero_inflation_rate"]
    abundances_raw = abundances_raw * zero_mask

    # Normalize to relative abundances
    total = abundances_raw.sum()
    if total > 0:
        abundances_raw = abundances_raw / total

    # Create abundance dictionary
    abundances = {
        marker_id: float(abund)
        for marker_id, abund in zip(marker_ids, abundances_raw)
    }

    return CommunityProfile(
        sample_id=sample_id,
        abundances=abundances,
        state="healthy",
    )


def apply_dysbiosis(
    healthy_profile: CommunityProfile,
    dysbiosis_type: DysbiosisType,
    effect_size: float,
    marker_groups: dict[str, MarkerGroup] | None = None,
    rng: np.random.Generator | None = None,
) -> CommunityProfile:
    """Apply dysbiosis transformation to a healthy community.

    Args:
        healthy_profile: Baseline healthy community
        dysbiosis_type: Type of dysbiosis to apply
        effect_size: Effect size (Cohen's d)
        marker_groups: Optional marker-to-group mapping
        rng: Random number generator

    Returns:
        CommunityProfile with dysbiotic state
    """
    if rng is None:
        rng = np.random.default_rng()

    if dysbiosis_type == DysbiosisType.ALPHA_DIVERSITY:
        return _apply_alpha_dysbiosis(healthy_profile, effect_size, rng)
    elif dysbiosis_type == DysbiosisType.BETA_DIVERSITY:
        return _apply_beta_dysbiosis(healthy_profile, effect_size, rng)
    elif dysbiosis_type == DysbiosisType.GROUP_DEPLETION:
        return _apply_group_depletion(
            healthy_profile, effect_size, marker_groups, rng
        )
    elif dysbiosis_type == DysbiosisType.COMBINED:
        return _apply_combined_dysbiosis(
            healthy_profile, effect_size, marker_groups, rng
        )
    else:
        raise ValueError(f"Unknown dysbiosis type: {dysbiosis_type}")


def _apply_alpha_dysbiosis(
    profile: CommunityProfile,
    effect_size: float,
    rng: np.random.Generator,
) -> CommunityProfile:
    """Apply alpha diversity reduction dysbiosis.

    Reduces evenness by increasing dominance of already-abundant markers.
    """
    params = DYSBIOSIS_PARAMS["alpha_diversity"]

    abundances = dict(profile.abundances)

    # Calculate diversity reduction factor
    reduction_factor = effect_size * params["diversity_reduction_per_d"]

    # Get sorted abundances
    sorted_markers = sorted(abundances.keys(), key=lambda m: abundances[m], reverse=True)

    # Increase dominance of top markers, reduce rare markers
    total = sum(abundances.values())
    if total == 0:
        return CommunityProfile(
            sample_id=profile.sample_id + "_dysbiotic",
            abundances=abundances,
            state="dysbiotic",
        )

    n_markers = len(sorted_markers)
    for i, marker in enumerate(sorted_markers):
        # Top markers get boost, bottom markers get reduced
        rank_factor = 1.0 - (2.0 * i / n_markers)  # +1 to -1
        adjustment = 1.0 + rank_factor * reduction_factor

        # Add some noise
        adjustment *= 1.0 + rng.normal(0, 0.1)
        adjustment = max(0.0, adjustment)

        abundances[marker] *= adjustment

    # Renormalize
    total = sum(abundances.values())
    if total > 0:
        abundances = {k: v / total for k, v in abundances.items()}

    return CommunityProfile(
        sample_id=profile.sample_id + "_dysbiotic",
        abundances=abundances,
        state="dysbiotic",
    )


def _apply_beta_dysbiosis(
    profile: CommunityProfile,
    effect_size: float,
    rng: np.random.Generator,
) -> CommunityProfile:
    """Apply beta diversity shift dysbiosis.

    Reshuffles abundance distribution to create compositional shift.
    """
    params = DYSBIOSIS_PARAMS["beta_diversity"]

    abundances = dict(profile.abundances)
    markers = list(abundances.keys())

    # Fraction of markers to alter
    shift_fraction = min(1.0, effect_size * params["shift_fraction_per_d"])
    n_altered = max(1, int(len(markers) * shift_fraction))

    # Select random markers to alter
    altered_markers = rng.choice(markers, size=n_altered, replace=False)

    # Swap or redistribute abundances
    for i in range(0, len(altered_markers) - 1, 2):
        m1, m2 = altered_markers[i], altered_markers[i + 1]
        # Partial swap based on effect size
        a1, a2 = abundances[m1], abundances[m2]
        swap_rate = min(1.0, effect_size)
        abundances[m1] = a1 * (1 - swap_rate) + a2 * swap_rate
        abundances[m2] = a2 * (1 - swap_rate) + a1 * swap_rate

    # Add noise
    noise_factor = params["noise_factor"]
    for marker in markers:
        abundances[marker] *= 1.0 + rng.normal(0, noise_factor)
        abundances[marker] = max(0.0, abundances[marker])

    # Renormalize
    total = sum(abundances.values())
    if total > 0:
        abundances = {k: v / total for k, v in abundances.items()}

    return CommunityProfile(
        sample_id=profile.sample_id + "_dysbiotic",
        abundances=abundances,
        state="dysbiotic",
    )


def _apply_group_depletion(
    profile: CommunityProfile,
    effect_size: float,
    marker_groups: dict[str, MarkerGroup] | None,
    rng: np.random.Generator,
) -> CommunityProfile:
    """Apply targeted group depletion dysbiosis (e.g., crAss loss)."""
    params = DYSBIOSIS_PARAMS["group_depletion"]

    abundances = dict(profile.abundances)
    depleted_group = params["depleted_group"]
    depletion_factor = effect_size * params["depletion_factor_per_d"]
    spillover_rate = params["spillover_rate"]

    if marker_groups is None:
        # Without group info, deplete random subset
        n_deplete = int(len(abundances) * 0.3)  # Deplete 30% of markers
        depleted_markers = rng.choice(
            list(abundances.keys()), size=n_deplete, replace=False
        )
    else:
        depleted_markers = [
            m for m, g in marker_groups.items() if g == depleted_group
        ]

    # Calculate abundance to redistribute
    depleted_abundance = 0.0
    for marker in depleted_markers:
        if marker in abundances:
            lost = abundances[marker] * depletion_factor
            lost *= 1.0 + rng.normal(0, 0.1)  # Add noise
            lost = min(lost, abundances[marker])
            depleted_abundance += lost
            abundances[marker] -= lost
            abundances[marker] = max(0.0, abundances[marker])

    # Redistribute some abundance to other markers (spillover)
    other_markers = [m for m in abundances.keys() if m not in depleted_markers]
    if other_markers and spillover_rate > 0:
        spillover_total = depleted_abundance * spillover_rate
        spillover_per_marker = spillover_total / len(other_markers)
        for marker in other_markers:
            abundances[marker] += spillover_per_marker * (1.0 + rng.normal(0, 0.2))
            abundances[marker] = max(0.0, abundances[marker])

    # Renormalize
    total = sum(abundances.values())
    if total > 0:
        abundances = {k: v / total for k, v in abundances.items()}

    return CommunityProfile(
        sample_id=profile.sample_id + "_dysbiotic",
        abundances=abundances,
        state="dysbiotic",
    )


def _apply_combined_dysbiosis(
    profile: CommunityProfile,
    effect_size: float,
    marker_groups: dict[str, MarkerGroup] | None,
    rng: np.random.Generator,
) -> CommunityProfile:
    """Apply combined dysbiosis effects."""
    params = DYSBIOSIS_PARAMS["combined"]

    # Apply each effect with weighted effect sizes
    alpha_effect = effect_size * params["alpha_weight"]
    beta_effect = effect_size * params["beta_weight"]
    depletion_effect = effect_size * params["depletion_weight"]

    # Chain transformations
    result = _apply_alpha_dysbiosis(profile, alpha_effect, rng)
    result = _apply_beta_dysbiosis(result, beta_effect, rng)
    result = _apply_group_depletion(result, depletion_effect, marker_groups, rng)

    # Update sample ID
    return CommunityProfile(
        sample_id=profile.sample_id + "_dysbiotic",
        abundances=result.abundances,
        state="dysbiotic",
    )


def generate_study_cohort(
    n_healthy: int,
    n_dysbiotic: int,
    n_markers: int,
    dysbiosis_type: DysbiosisType,
    effect_size: float,
    cohort_name: str = "cohort",
    random_seed: int | None = None,
) -> Cohort:
    """Generate a complete study cohort with matched cases and controls.

    Args:
        n_healthy: Number of healthy (control) samples
        n_dysbiotic: Number of dysbiotic (case) samples
        n_markers: Number of markers per sample
        dysbiosis_type: Type of dysbiosis for case samples
        effect_size: Effect size (Cohen's d) for dysbiosis
        cohort_name: Name for the cohort
        random_seed: Random seed for reproducibility

    Returns:
        Cohort with healthy and dysbiotic samples
    """
    rng = np.random.default_rng(random_seed)

    # Generate marker IDs with group assignments
    marker_ids, marker_groups = generate_marker_ids(n_markers)

    # Generate healthy samples
    healthy_samples = []
    for i in range(n_healthy):
        sample = generate_healthy_community(
            sample_id=f"{cohort_name}_healthy_{i:04d}",
            marker_ids=marker_ids,
            marker_groups=marker_groups,
            rng=rng,
        )
        healthy_samples.append(sample)

    # Generate dysbiotic samples (from healthy templates)
    dysbiotic_samples = []
    for i in range(n_dysbiotic):
        # Create healthy template first
        template = generate_healthy_community(
            sample_id=f"{cohort_name}_case_{i:04d}",
            marker_ids=marker_ids,
            marker_groups=marker_groups,
            rng=rng,
        )
        # Apply dysbiosis
        dysbiotic = apply_dysbiosis(
            template,
            dysbiosis_type=dysbiosis_type,
            effect_size=effect_size,
            marker_groups=marker_groups,
            rng=rng,
        )
        dysbiotic_samples.append(dysbiotic)

    return Cohort(
        name=cohort_name,
        healthy_samples=healthy_samples,
        dysbiotic_samples=dysbiotic_samples,
        marker_ids=marker_ids,
        dysbiosis_type=dysbiosis_type,
        effect_size=effect_size,
    )


def subsample_markers(
    cohort: Cohort,
    n_markers: int,
    random_seed: int | None = None,
) -> Cohort:
    """Subsample markers from a cohort for power testing.

    Args:
        cohort: Original cohort with full marker set
        n_markers: Number of markers to subsample
        random_seed: Random seed for reproducibility

    Returns:
        New Cohort with subsampled markers
    """
    rng = np.random.default_rng(random_seed)

    if n_markers >= len(cohort.marker_ids):
        return cohort

    # Sample markers
    sampled_markers = list(rng.choice(
        cohort.marker_ids, size=n_markers, replace=False
    ))

    # Subsample healthy samples
    new_healthy = []
    for sample in cohort.healthy_samples:
        new_abundances = {
            m: sample.abundances.get(m, 0.0) for m in sampled_markers
        }
        # Renormalize
        total = sum(new_abundances.values())
        if total > 0:
            new_abundances = {k: v / total for k, v in new_abundances.items()}
        new_healthy.append(CommunityProfile(
            sample_id=sample.sample_id,
            abundances=new_abundances,
            state=sample.state,
        ))

    # Subsample dysbiotic samples
    new_dysbiotic = []
    for sample in cohort.dysbiotic_samples:
        new_abundances = {
            m: sample.abundances.get(m, 0.0) for m in sampled_markers
        }
        # Renormalize
        total = sum(new_abundances.values())
        if total > 0:
            new_abundances = {k: v / total for k, v in new_abundances.items()}
        new_dysbiotic.append(CommunityProfile(
            sample_id=sample.sample_id,
            abundances=new_abundances,
            state=sample.state,
        ))

    return Cohort(
        name=cohort.name + f"_n{n_markers}",
        healthy_samples=new_healthy,
        dysbiotic_samples=new_dysbiotic,
        marker_ids=sampled_markers,
        dysbiosis_type=cohort.dysbiosis_type,
        effect_size=cohort.effect_size,
    )


def export_cohort_tsv(cohort: Cohort, filepath: str) -> None:
    """Export cohort to TSV file format.

    Args:
        cohort: Cohort to export
        filepath: Output file path
    """
    with open(filepath, "w") as f:
        # Header
        header = ["sample_id", "state"] + cohort.marker_ids
        f.write("\t".join(header) + "\n")

        # Samples
        for sample in cohort.all_samples:
            row = [sample.sample_id, sample.state]
            row.extend(str(sample.abundances.get(m, 0.0)) for m in cohort.marker_ids)
            f.write("\t".join(row) + "\n")


def calculate_cohort_diversity_stats(cohort: Cohort) -> dict:
    """Calculate diversity statistics for a cohort.

    Args:
        cohort: Cohort to analyze

    Returns:
        Dictionary with diversity statistics
    """
    healthy_shannon = [s.shannon_diversity() for s in cohort.healthy_samples]
    dysbiotic_shannon = [s.shannon_diversity() for s in cohort.dysbiotic_samples]

    healthy_simpson = [s.simpson_diversity() for s in cohort.healthy_samples]
    dysbiotic_simpson = [s.simpson_diversity() for s in cohort.dysbiotic_samples]

    healthy_richness = [s.richness for s in cohort.healthy_samples]
    dysbiotic_richness = [s.richness for s in cohort.dysbiotic_samples]

    def mean_std(values: list[float]) -> tuple[float, float]:
        if not values:
            return 0.0, 0.0
        m = sum(values) / len(values)
        if len(values) > 1:
            s = math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - 1))
        else:
            s = 0.0
        return m, s

    h_shan_mean, h_shan_std = mean_std(healthy_shannon)
    d_shan_mean, d_shan_std = mean_std(dysbiotic_shannon)

    h_simp_mean, h_simp_std = mean_std(healthy_simpson)
    d_simp_mean, d_simp_std = mean_std(dysbiotic_simpson)

    h_rich_mean, h_rich_std = mean_std([float(r) for r in healthy_richness])
    d_rich_mean, d_rich_std = mean_std([float(r) for r in dysbiotic_richness])

    return {
        "healthy": {
            "n": len(cohort.healthy_samples),
            "shannon_mean": h_shan_mean,
            "shannon_std": h_shan_std,
            "simpson_mean": h_simp_mean,
            "simpson_std": h_simp_std,
            "richness_mean": h_rich_mean,
            "richness_std": h_rich_std,
        },
        "dysbiotic": {
            "n": len(cohort.dysbiotic_samples),
            "shannon_mean": d_shan_mean,
            "shannon_std": d_shan_std,
            "simpson_mean": d_simp_mean,
            "simpson_std": d_simp_std,
            "richness_mean": d_rich_mean,
            "richness_std": d_rich_std,
        },
        "effect_size": cohort.effect_size,
        "dysbiosis_type": cohort.dysbiosis_type.value,
    }

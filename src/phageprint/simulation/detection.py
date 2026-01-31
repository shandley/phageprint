"""Statistical methods for dysbiosis detection.

Implements various approaches to detect community differences
between healthy and dysbiotic samples.
"""

import math
from typing import Callable

import numpy as np
from scipy import stats
from scipy.spatial.distance import braycurtis, pdist, squareform

from .config import PERMANOVA_PARAMS, RF_PARAMS
from .models import (
    Cohort,
    CommunityProfile,
    DetectionMethod,
    DetectionResult,
)


def detect_dysbiosis(
    cohort: Cohort,
    method: DetectionMethod,
    alpha: float = 0.05,
    quick: bool = False,
) -> DetectionResult:
    """Detect dysbiosis using specified method.

    Args:
        cohort: Study cohort with healthy and dysbiotic samples
        method: Detection method to use
        alpha: Significance threshold
        quick: Use fewer permutations for speed

    Returns:
        DetectionResult with p-value and statistics
    """
    if method == DetectionMethod.PERMANOVA:
        return detect_permanova(cohort, alpha, quick)
    elif method == DetectionMethod.TTEST:
        return detect_univariate_ttest(cohort, alpha)
    elif method == DetectionMethod.ECOLOGICAL_INDEX:
        return detect_ecological_index(cohort, alpha)
    elif method == DetectionMethod.RANDOM_FOREST:
        return detect_random_forest(cohort, alpha, quick)
    else:
        raise ValueError(f"Unknown detection method: {method}")


def detect_permanova(
    cohort: Cohort,
    alpha: float = 0.05,
    quick: bool = False,
) -> DetectionResult:
    """Detect community differences using PERMANOVA.

    PERMANOVA (Permutational Multivariate Analysis of Variance) tests
    whether community composition differs between groups using
    distance-based partitioning.

    Args:
        cohort: Study cohort
        alpha: Significance threshold
        quick: Use fewer permutations

    Returns:
        DetectionResult with pseudo-F statistic and permutation p-value
    """
    n_perms = (
        PERMANOVA_PARAMS["n_permutations_quick"]
        if quick
        else PERMANOVA_PARAMS["n_permutations"]
    )

    # Build abundance matrix
    all_samples = cohort.all_samples
    n_samples = len(all_samples)

    matrix = np.zeros((n_samples, cohort.n_markers))
    groups = []

    for i, sample in enumerate(all_samples):
        matrix[i, :] = sample.get_abundance_vector(cohort.marker_ids)
        groups.append(0 if sample.state == "healthy" else 1)

    groups = np.array(groups)

    # Compute Bray-Curtis distance matrix
    # Handle zero rows by adding small epsilon
    matrix = matrix + 1e-10
    dist_matrix = squareform(pdist(matrix, metric="braycurtis"))

    # Calculate observed pseudo-F statistic
    observed_f = _calculate_pseudo_f(dist_matrix, groups)

    # Permutation test
    n_greater = 0
    for _ in range(n_perms):
        perm_groups = np.random.permutation(groups)
        perm_f = _calculate_pseudo_f(dist_matrix, perm_groups)
        if perm_f >= observed_f:
            n_greater += 1

    p_value = (n_greater + 1) / (n_perms + 1)

    return DetectionResult(
        method=DetectionMethod.PERMANOVA,
        p_value=p_value,
        statistic=observed_f,
        significant=p_value < alpha,
        effect_size_observed=_estimate_r2(observed_f, n_samples, 2),
    )


def _calculate_pseudo_f(dist_matrix: np.ndarray, groups: np.ndarray) -> float:
    """Calculate pseudo-F statistic for PERMANOVA.

    pseudo-F = (SS_between / df_between) / (SS_within / df_within)
    """
    n = len(groups)
    unique_groups = np.unique(groups)
    n_groups = len(unique_groups)

    if n_groups < 2:
        return 0.0

    # Convert distance matrix to squared distances
    dist_sq = dist_matrix ** 2

    # Total sum of squares
    ss_total = np.sum(dist_sq) / (2 * n)

    # Within-group sum of squares
    ss_within = 0.0
    for g in unique_groups:
        mask = groups == g
        n_g = np.sum(mask)
        if n_g > 1:
            group_dist = dist_sq[np.ix_(mask, mask)]
            ss_within += np.sum(group_dist) / (2 * n_g)

    # Between-group sum of squares
    ss_between = ss_total - ss_within

    # Degrees of freedom
    df_between = n_groups - 1
    df_within = n - n_groups

    if df_within <= 0 or ss_within == 0:
        return 0.0

    # pseudo-F statistic
    f_stat = (ss_between / df_between) / (ss_within / df_within)
    return f_stat


def _estimate_r2(f_stat: float, n: int, k: int) -> float:
    """Estimate R-squared (effect size) from F-statistic."""
    if f_stat == 0:
        return 0.0
    df_between = k - 1
    df_within = n - k
    r2 = (f_stat * df_between) / (f_stat * df_between + df_within)
    return r2


def detect_univariate_ttest(
    cohort: Cohort,
    alpha: float = 0.05,
) -> DetectionResult:
    """Detect dysbiosis using per-marker t-tests with correction.

    Performs independent t-tests for each marker and uses
    Bonferroni correction for multiple testing.

    Args:
        cohort: Study cohort
        alpha: Significance threshold

    Returns:
        DetectionResult with minimum corrected p-value
    """
    p_values = []

    for marker_id in cohort.marker_ids:
        healthy_values = [
            s.abundances.get(marker_id, 0.0) for s in cohort.healthy_samples
        ]
        dysbiotic_values = [
            s.abundances.get(marker_id, 0.0) for s in cohort.dysbiotic_samples
        ]

        # Welch's t-test (unequal variances)
        if len(healthy_values) < 2 or len(dysbiotic_values) < 2:
            continue

        # Check for zero variance
        if np.std(healthy_values) == 0 and np.std(dysbiotic_values) == 0:
            continue

        stat, p = stats.ttest_ind(
            healthy_values, dysbiotic_values, equal_var=False
        )
        p_values.append(p)

    if not p_values:
        return DetectionResult(
            method=DetectionMethod.TTEST,
            p_value=1.0,
            statistic=0.0,
            significant=False,
        )

    # Bonferroni correction
    min_p = min(p_values)
    corrected_p = min(1.0, min_p * len(p_values))

    # Calculate average effect size across significant markers
    n_significant = sum(1 for p in p_values if p * len(p_values) < alpha)

    return DetectionResult(
        method=DetectionMethod.TTEST,
        p_value=corrected_p,
        statistic=float(n_significant),
        significant=corrected_p < alpha,
    )


def detect_ecological_index(
    cohort: Cohort,
    alpha: float = 0.05,
) -> DetectionResult:
    """Detect dysbiosis by comparing Shannon diversity indices.

    Uses Welch's t-test to compare alpha diversity between groups.

    Args:
        cohort: Study cohort
        alpha: Significance threshold

    Returns:
        DetectionResult with t-statistic and p-value
    """
    healthy_diversity = [s.shannon_diversity() for s in cohort.healthy_samples]
    dysbiotic_diversity = [s.shannon_diversity() for s in cohort.dysbiotic_samples]

    if len(healthy_diversity) < 2 or len(dysbiotic_diversity) < 2:
        return DetectionResult(
            method=DetectionMethod.ECOLOGICAL_INDEX,
            p_value=1.0,
            statistic=0.0,
            significant=False,
        )

    stat, p_value = stats.ttest_ind(
        healthy_diversity, dysbiotic_diversity, equal_var=False
    )

    # Calculate Cohen's d effect size
    n1, n2 = len(healthy_diversity), len(dysbiotic_diversity)
    mean1, mean2 = np.mean(healthy_diversity), np.mean(dysbiotic_diversity)
    std1, std2 = np.std(healthy_diversity, ddof=1), np.std(dysbiotic_diversity, ddof=1)

    # Pooled standard deviation
    pooled_std = np.sqrt(
        ((n1 - 1) * std1 ** 2 + (n2 - 1) * std2 ** 2) / (n1 + n2 - 2)
    )
    cohens_d = (mean1 - mean2) / pooled_std if pooled_std > 0 else 0.0

    return DetectionResult(
        method=DetectionMethod.ECOLOGICAL_INDEX,
        p_value=p_value,
        statistic=stat,
        significant=p_value < alpha,
        effect_size_observed=abs(cohens_d),
    )


def detect_random_forest(
    cohort: Cohort,
    alpha: float = 0.05,
    quick: bool = False,
) -> DetectionResult:
    """Detect dysbiosis using Random Forest classifier with permutation test.

    Trains a classifier to distinguish healthy from dysbiotic samples
    and assesses significance via permutation test on accuracy.

    Args:
        cohort: Study cohort
        alpha: Significance threshold
        quick: Use fewer permutations

    Returns:
        DetectionResult with classification accuracy and p-value
    """
    try:
        from sklearn.ensemble import RandomForestClassifier
        from sklearn.model_selection import cross_val_score
    except ImportError:
        # Fall back to PERMANOVA if sklearn not available
        return detect_permanova(cohort, alpha, quick)

    n_perms = RF_PARAMS["n_permutations"] // 2 if quick else RF_PARAMS["n_permutations"]

    # Build feature matrix
    all_samples = cohort.all_samples
    X = np.array([
        s.get_abundance_vector(cohort.marker_ids) for s in all_samples
    ])
    y = np.array([0 if s.state == "healthy" else 1 for s in all_samples])

    # Train classifier with cross-validation
    clf = RandomForestClassifier(
        n_estimators=RF_PARAMS["n_estimators"],
        max_depth=RF_PARAMS["max_depth"],
        min_samples_split=RF_PARAMS["min_samples_split"],
        random_state=42,
        n_jobs=-1,
    )

    # Get observed accuracy (5-fold CV)
    n_folds = min(5, min(np.sum(y == 0), np.sum(y == 1)))
    if n_folds < 2:
        return DetectionResult(
            method=DetectionMethod.RANDOM_FOREST,
            p_value=1.0,
            statistic=0.5,
            significant=False,
        )

    observed_scores = cross_val_score(clf, X, y, cv=n_folds)
    observed_accuracy = np.mean(observed_scores)

    # Permutation test
    n_greater = 0
    for _ in range(n_perms):
        perm_y = np.random.permutation(y)
        perm_scores = cross_val_score(clf, X, perm_y, cv=n_folds)
        perm_accuracy = np.mean(perm_scores)
        if perm_accuracy >= observed_accuracy:
            n_greater += 1

    p_value = (n_greater + 1) / (n_perms + 1)

    return DetectionResult(
        method=DetectionMethod.RANDOM_FOREST,
        p_value=p_value,
        statistic=observed_accuracy,
        significant=p_value < alpha,
        effect_size_observed=2 * (observed_accuracy - 0.5),  # Scale to [-1, 1]
    )


def calculate_bray_curtis_matrix(cohort: Cohort) -> np.ndarray:
    """Calculate Bray-Curtis dissimilarity matrix for cohort.

    Args:
        cohort: Study cohort

    Returns:
        Square distance matrix (samples x samples)
    """
    all_samples = cohort.all_samples
    n_samples = len(all_samples)

    matrix = np.zeros((n_samples, cohort.n_markers))
    for i, sample in enumerate(all_samples):
        matrix[i, :] = sample.get_abundance_vector(cohort.marker_ids)

    # Add small epsilon to handle zeros
    matrix = matrix + 1e-10

    return squareform(pdist(matrix, metric="braycurtis"))


def calculate_effect_size(cohort: Cohort) -> dict:
    """Calculate various effect size metrics for a cohort.

    Args:
        cohort: Study cohort

    Returns:
        Dictionary with effect size metrics
    """
    # Shannon diversity effect size
    healthy_shannon = [s.shannon_diversity() for s in cohort.healthy_samples]
    dysbiotic_shannon = [s.shannon_diversity() for s in cohort.dysbiotic_samples]

    n1, n2 = len(healthy_shannon), len(dysbiotic_shannon)

    if n1 < 2 or n2 < 2:
        return {"shannon_cohens_d": 0.0, "bray_curtis_mean": 0.0}

    mean1, mean2 = np.mean(healthy_shannon), np.mean(dysbiotic_shannon)
    std1, std2 = np.std(healthy_shannon, ddof=1), np.std(dysbiotic_shannon, ddof=1)

    pooled_std = np.sqrt(
        ((n1 - 1) * std1 ** 2 + (n2 - 1) * std2 ** 2) / (n1 + n2 - 2)
    )
    shannon_d = (mean1 - mean2) / pooled_std if pooled_std > 0 else 0.0

    # Bray-Curtis mean dissimilarity between groups
    bc_matrix = calculate_bray_curtis_matrix(cohort)
    n_healthy = len(cohort.healthy_samples)

    between_group_distances = []
    for i in range(n_healthy):
        for j in range(n_healthy, len(cohort.all_samples)):
            between_group_distances.append(bc_matrix[i, j])

    bc_mean = np.mean(between_group_distances) if between_group_distances else 0.0

    return {
        "shannon_cohens_d": abs(shannon_d),
        "bray_curtis_mean": bc_mean,
        "simulated_effect_size": cohort.effect_size,
    }

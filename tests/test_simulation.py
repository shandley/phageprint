"""Tests for the simulation module."""

import json
import math
import tempfile
from pathlib import Path

import numpy as np
import pytest

from phageprint.simulation import (
    # Models
    CommunityProfile,
    Cohort,
    DetectionMethod,
    DetectionResult,
    DysbiosisType,
    MarkerGroup,
    PowerReport,
    PowerResult,
    SimulationConfig,
    ValidationResult,
    # Config
    DEFAULT_ALPHA,
    DEFAULT_EFFECT_SIZES,
    COMMUNITY_PARAMS,
    MARKER_GROUP_COMPOSITION,
    # Community
    generate_marker_ids,
    generate_healthy_community,
    apply_dysbiosis,
    generate_study_cohort,
    subsample_markers,
    export_cohort_tsv,
    calculate_cohort_diversity_stats,
    # Detection
    detect_dysbiosis,
    detect_permanova,
    detect_ecological_index,
    detect_univariate_ttest,
    calculate_bray_curtis_matrix,
    # Power
    run_single_iteration,
    calculate_power,
    run_power_study,
    save_power_report,
    load_power_report,
    generate_power_table,
    find_minimum_markers,
)


# =============================================================================
# Model Tests
# =============================================================================


class TestCommunityProfile:
    """Tests for CommunityProfile dataclass."""

    def test_create_profile(self):
        """Test basic profile creation."""
        profile = CommunityProfile(
            sample_id="test_001",
            abundances={"marker_a": 0.5, "marker_b": 0.3, "marker_c": 0.2},
            state="healthy",
        )
        assert profile.sample_id == "test_001"
        assert profile.state == "healthy"
        assert profile.n_markers == 3
        assert abs(profile.total_abundance - 1.0) < 0.01

    def test_shannon_diversity(self):
        """Test Shannon diversity calculation."""
        # Equal abundances should give maximum diversity
        equal = CommunityProfile(
            sample_id="equal",
            abundances={"a": 0.25, "b": 0.25, "c": 0.25, "d": 0.25},
            state="healthy",
        )
        # ln(4) ≈ 1.386
        assert abs(equal.shannon_diversity() - math.log(4)) < 0.01

        # Single dominant should give lower diversity
        dominant = CommunityProfile(
            sample_id="dominant",
            abundances={"a": 0.97, "b": 0.01, "c": 0.01, "d": 0.01},
            state="healthy",
        )
        assert dominant.shannon_diversity() < equal.shannon_diversity()

    def test_simpson_diversity(self):
        """Test Simpson diversity calculation."""
        # Equal abundances
        equal = CommunityProfile(
            sample_id="equal",
            abundances={"a": 0.25, "b": 0.25, "c": 0.25, "d": 0.25},
            state="healthy",
        )
        # Simpson = 1 - sum(p^2) = 1 - 4*(0.25)^2 = 0.75
        assert abs(equal.simpson_diversity() - 0.75) < 0.01

    def test_richness(self):
        """Test richness calculation."""
        profile = CommunityProfile(
            sample_id="test",
            abundances={"a": 0.5, "b": 0.3, "c": 0.0, "d": 0.2},
            state="healthy",
        )
        assert profile.richness == 3  # c has zero abundance

    def test_normalize(self):
        """Test abundance normalization."""
        profile = CommunityProfile(
            sample_id="test",
            abundances={"a": 10, "b": 30, "c": 60},
            state="healthy",
        )
        normalized = profile.normalize()
        assert abs(normalized.total_abundance - 1.0) < 0.001
        assert abs(normalized.abundances["a"] - 0.1) < 0.001

    def test_get_abundance_vector(self):
        """Test ordered abundance vector extraction."""
        profile = CommunityProfile(
            sample_id="test",
            abundances={"c": 0.3, "a": 0.5, "b": 0.2},
            state="healthy",
        )
        vector = profile.get_abundance_vector(["a", "b", "c"])
        assert vector == [0.5, 0.2, 0.3]


class TestPowerResult:
    """Tests for PowerResult dataclass."""

    def test_power_calculation(self):
        """Test power calculation from counts."""
        result = PowerResult(
            n_markers=50,
            sample_size=20,
            effect_size=0.5,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            detection_method=DetectionMethod.PERMANOVA,
            n_iterations=100,
            n_significant=80,
        )
        assert result.power == 0.8
        assert result.power_percent == 80.0

    def test_wilson_ci(self):
        """Test Wilson confidence interval calculation."""
        result = PowerResult(
            n_markers=50,
            sample_size=20,
            effect_size=0.5,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            detection_method=DetectionMethod.PERMANOVA,
            n_iterations=100,
            n_significant=50,
        )
        # For p=0.5, n=100, CI should be roughly (0.40, 0.60)
        assert 0.35 < result.power_ci_lower < 0.45
        assert 0.55 < result.power_ci_upper < 0.65

    def test_to_dict(self):
        """Test JSON serialization."""
        result = PowerResult(
            n_markers=50,
            sample_size=20,
            effect_size=0.5,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            detection_method=DetectionMethod.PERMANOVA,
            n_iterations=100,
            n_significant=80,
        )
        d = result.to_dict()
        assert d["n_markers"] == 50
        assert d["power"] == 0.8
        assert d["dysbiosis_type"] == "alpha_diversity"


class TestSimulationConfig:
    """Tests for SimulationConfig dataclass."""

    def test_default_config(self):
        """Test default configuration values."""
        config = SimulationConfig()
        assert config.n_iterations == 1000
        assert config.alpha == 0.05
        assert len(config.marker_counts) > 0
        assert len(config.sample_sizes) > 0

    def test_total_conditions(self):
        """Test total conditions calculation."""
        config = SimulationConfig(
            marker_counts=[10, 50],
            sample_sizes=[20],
            effect_sizes=[0.5],
            dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
            detection_methods=[DetectionMethod.PERMANOVA],
        )
        assert config.total_conditions == 2


# =============================================================================
# Community Generation Tests
# =============================================================================


class TestCommunityGeneration:
    """Tests for community generation functions."""

    def test_generate_marker_ids(self):
        """Test marker ID generation."""
        ids, groups = generate_marker_ids(10, prefix="test")
        assert len(ids) == 10
        assert all(id.startswith("test_") for id in ids)
        assert len(groups) == 10
        assert all(isinstance(g, MarkerGroup) for g in groups.values())

    def test_generate_marker_ids_no_groups(self):
        """Test marker ID generation without groups."""
        ids, groups = generate_marker_ids(10, with_groups=False)
        assert len(ids) == 10
        assert len(groups) == 0

    def test_generate_healthy_community(self):
        """Test healthy community generation."""
        rng = np.random.default_rng(42)
        ids, groups = generate_marker_ids(50)

        profile = generate_healthy_community(
            sample_id="test_001",
            marker_ids=ids,
            marker_groups=groups,
            rng=rng,
        )

        assert profile.sample_id == "test_001"
        assert profile.state == "healthy"
        assert profile.n_markers == 50
        assert abs(profile.total_abundance - 1.0) < 0.01  # Should be normalized

    def test_generate_healthy_community_reproducible(self):
        """Test that community generation is reproducible with seed."""
        ids, groups = generate_marker_ids(50)

        rng1 = np.random.default_rng(42)
        profile1 = generate_healthy_community("test", ids, groups, rng1)

        rng2 = np.random.default_rng(42)
        profile2 = generate_healthy_community("test", ids, groups, rng2)

        for m in ids:
            assert profile1.abundances[m] == profile2.abundances[m]

    def test_apply_alpha_dysbiosis(self):
        """Test alpha diversity dysbiosis application."""
        ids, groups = generate_marker_ids(50)
        rng = np.random.default_rng(42)

        healthy = generate_healthy_community("test", ids, groups, rng)
        dysbiotic = apply_dysbiosis(
            healthy,
            DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.8,
            marker_groups=groups,
            rng=rng,
        )

        assert dysbiotic.state == "dysbiotic"
        assert dysbiotic.n_markers == healthy.n_markers
        # Alpha dysbiosis should reduce diversity
        # (though not guaranteed due to randomness)

    def test_apply_group_depletion(self):
        """Test group depletion dysbiosis."""
        ids, groups = generate_marker_ids(50)
        rng = np.random.default_rng(42)

        healthy = generate_healthy_community("test", ids, groups, rng)
        dysbiotic = apply_dysbiosis(
            healthy,
            DysbiosisType.GROUP_DEPLETION,
            effect_size=0.8,
            marker_groups=groups,
            rng=rng,
        )

        assert dysbiotic.state == "dysbiotic"

    def test_generate_study_cohort(self):
        """Test full cohort generation."""
        cohort = generate_study_cohort(
            n_healthy=10,
            n_dysbiotic=10,
            n_markers=50,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.5,
            random_seed=42,
        )

        assert cohort.n_healthy == 10
        assert cohort.n_dysbiotic == 10
        assert cohort.n_markers == 50
        assert len(cohort.all_samples) == 20
        assert all(s.state == "healthy" for s in cohort.healthy_samples)
        assert all(s.state == "dysbiotic" for s in cohort.dysbiotic_samples)

    def test_subsample_markers(self):
        """Test marker subsampling."""
        cohort = generate_study_cohort(
            n_healthy=5,
            n_dysbiotic=5,
            n_markers=100,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.5,
            random_seed=42,
        )

        subsampled = subsample_markers(cohort, n_markers=25, random_seed=42)

        assert subsampled.n_markers == 25
        assert subsampled.n_healthy == 5
        assert subsampled.n_dysbiotic == 5
        assert all(s.n_markers == 25 for s in subsampled.all_samples)

    def test_export_cohort_tsv(self):
        """Test TSV export."""
        cohort = generate_study_cohort(
            n_healthy=5,
            n_dysbiotic=5,
            n_markers=10,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.5,
            random_seed=42,
        )

        with tempfile.NamedTemporaryFile(mode="w", suffix=".tsv", delete=False) as f:
            filepath = f.name

        try:
            export_cohort_tsv(cohort, filepath)

            with open(filepath) as f:
                lines = f.readlines()

            assert len(lines) == 11  # header + 10 samples
            assert "sample_id" in lines[0]
            assert "state" in lines[0]
        finally:
            Path(filepath).unlink()

    def test_calculate_cohort_diversity_stats(self):
        """Test diversity statistics calculation."""
        cohort = generate_study_cohort(
            n_healthy=20,
            n_dysbiotic=20,
            n_markers=50,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.8,
            random_seed=42,
        )

        stats = calculate_cohort_diversity_stats(cohort)

        assert "healthy" in stats
        assert "dysbiotic" in stats
        assert stats["healthy"]["n"] == 20
        assert stats["dysbiotic"]["n"] == 20
        assert stats["healthy"]["shannon_mean"] > 0
        assert stats["dysbiotic"]["shannon_mean"] > 0


# =============================================================================
# Detection Tests
# =============================================================================


class TestDetection:
    """Tests for detection methods."""

    @pytest.fixture
    def cohort_with_effect(self):
        """Generate cohort with strong effect for testing."""
        return generate_study_cohort(
            n_healthy=20,
            n_dysbiotic=20,
            n_markers=50,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=1.0,  # Strong effect
            random_seed=42,
        )

    @pytest.fixture
    def cohort_no_effect(self):
        """Generate cohort with no effect (null)."""
        return generate_study_cohort(
            n_healthy=20,
            n_dysbiotic=20,
            n_markers=50,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.0,  # No effect
            random_seed=42,
        )

    def test_detect_permanova(self, cohort_with_effect):
        """Test PERMANOVA detection."""
        result = detect_permanova(cohort_with_effect, quick=True)

        assert result.method == DetectionMethod.PERMANOVA
        assert 0 <= result.p_value <= 1
        assert result.statistic >= 0

    def test_detect_ecological_index(self, cohort_with_effect):
        """Test ecological index detection."""
        result = detect_ecological_index(cohort_with_effect)

        assert result.method == DetectionMethod.ECOLOGICAL_INDEX
        assert 0 <= result.p_value <= 1

    def test_detect_univariate_ttest(self, cohort_with_effect):
        """Test univariate t-test detection."""
        result = detect_univariate_ttest(cohort_with_effect)

        assert result.method == DetectionMethod.TTEST
        assert 0 <= result.p_value <= 1

    def test_detect_dysbiosis_dispatch(self, cohort_with_effect):
        """Test detection method dispatch."""
        for method in [
            DetectionMethod.PERMANOVA,
            DetectionMethod.TTEST,
            DetectionMethod.ECOLOGICAL_INDEX,
        ]:
            result = detect_dysbiosis(cohort_with_effect, method, quick=True)
            assert result.method == method

    def test_calculate_bray_curtis_matrix(self, cohort_with_effect):
        """Test Bray-Curtis distance matrix calculation."""
        matrix = calculate_bray_curtis_matrix(cohort_with_effect)

        n_samples = len(cohort_with_effect.all_samples)
        assert matrix.shape == (n_samples, n_samples)
        # Diagonal should be zero
        assert all(matrix[i, i] < 0.01 for i in range(n_samples))
        # Symmetric
        assert np.allclose(matrix, matrix.T)


# =============================================================================
# Power Analysis Tests
# =============================================================================


class TestPowerAnalysis:
    """Tests for power analysis functions."""

    def test_run_single_iteration(self):
        """Test single Monte Carlo iteration."""
        result = run_single_iteration(
            n_markers=50,
            sample_size=20,
            effect_size=0.5,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            detection_method=DetectionMethod.PERMANOVA,
            random_seed=42,
            quick_detection=True,
        )

        assert isinstance(result, DetectionResult)
        assert 0 <= result.p_value <= 1

    def test_calculate_power(self):
        """Test power calculation with few iterations."""
        result = calculate_power(
            n_markers=50,
            sample_size=20,
            effect_size=0.5,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            detection_method=DetectionMethod.PERMANOVA,
            n_iterations=10,  # Very few for testing
            random_seed=42,
            quick_detection=True,
        )

        assert result.n_markers == 50
        assert result.sample_size == 20
        assert result.n_iterations == 10
        assert 0 <= result.power <= 1
        assert len(result.p_values) == 10

    def test_run_power_study_minimal(self):
        """Test minimal power study."""
        config = SimulationConfig(
            n_iterations=5,  # Minimal
            marker_counts=[25, 50],
            sample_sizes=[10],
            effect_sizes=[0.5],
            dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
            detection_methods=[DetectionMethod.PERMANOVA],
            random_seed=42,
        )

        report = run_power_study(config, quick_detection=True)

        assert len(report.results) == 2  # 2 marker counts
        assert report.runtime_seconds > 0

    def test_power_report_serialization(self):
        """Test power report save/load."""
        config = SimulationConfig(
            n_iterations=5,
            marker_counts=[25],
            sample_sizes=[10],
            effect_sizes=[0.5],
            dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
            detection_methods=[DetectionMethod.PERMANOVA],
        )

        report = run_power_study(config, quick_detection=True)

        with tempfile.NamedTemporaryFile(mode="w", suffix=".json", delete=False) as f:
            filepath = f.name

        try:
            save_power_report(report, filepath)
            loaded = load_power_report(filepath)

            assert len(loaded.results) == len(report.results)
            assert loaded.config.n_iterations == report.config.n_iterations
        finally:
            Path(filepath).unlink()

    def test_generate_power_table(self):
        """Test power table generation."""
        config = SimulationConfig(
            n_iterations=5,
            marker_counts=[25, 50],
            sample_sizes=[10],
            effect_sizes=[0.5],
            dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
            detection_methods=[DetectionMethod.PERMANOVA],
        )

        report = run_power_study(config, quick_detection=True)
        table = generate_power_table(report)

        assert len(table) == 2
        assert all("markers" in row for row in table)
        assert all("power" in row for row in table)

    def test_find_minimum_markers(self):
        """Test minimum marker finding."""
        # Create a report with known power values
        results = [
            PowerResult(
                n_markers=25,
                sample_size=20,
                effect_size=0.5,
                dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
                detection_method=DetectionMethod.PERMANOVA,
                n_iterations=100,
                n_significant=50,  # 50% power
            ),
            PowerResult(
                n_markers=50,
                sample_size=20,
                effect_size=0.5,
                dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
                detection_method=DetectionMethod.PERMANOVA,
                n_iterations=100,
                n_significant=85,  # 85% power
            ),
        ]

        config = SimulationConfig(
            marker_counts=[25, 50],
            sample_sizes=[20],
            effect_sizes=[0.5],
        )
        report = PowerReport(config=config, results=results)

        recommendations = find_minimum_markers(
            report, target_power=0.80, effect_size=0.5
        )

        assert "recommendations" in recommendations
        assert "effect_0.5" in recommendations["recommendations"]
        assert recommendations["recommendations"]["effect_0.5"]["minimum_markers"] == 50


# =============================================================================
# Integration Tests
# =============================================================================


class TestIntegration:
    """Integration tests for the simulation module."""

    def test_full_power_workflow(self):
        """Test complete power analysis workflow."""
        # 1. Configure study
        config = SimulationConfig(
            n_iterations=10,
            marker_counts=[25, 50],
            sample_sizes=[20],
            effect_sizes=[0.5],
            dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
            detection_methods=[DetectionMethod.PERMANOVA],
            random_seed=42,
        )

        # 2. Run study
        report = run_power_study(config, quick_detection=True)

        # 3. Analyze results
        table = generate_power_table(report)
        recommendations = find_minimum_markers(report)

        # 4. Verify results
        assert len(report.results) == 2
        assert len(table) == 2
        assert "recommendations" in recommendations

    def test_community_to_detection_workflow(self):
        """Test community generation to detection workflow."""
        # Generate cohort
        cohort = generate_study_cohort(
            n_healthy=20,
            n_dysbiotic=20,
            n_markers=50,
            dysbiosis_type=DysbiosisType.ALPHA_DIVERSITY,
            effect_size=0.8,
            random_seed=42,
        )

        # Calculate diversity stats
        stats = calculate_cohort_diversity_stats(cohort)

        # Run detection
        result = detect_permanova(cohort, quick=True)

        # Verify
        assert stats["healthy"]["n"] == 20
        assert isinstance(result, DetectionResult)

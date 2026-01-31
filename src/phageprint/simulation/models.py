"""Data models for simulation study module.

Defines dataclasses for community profiles, simulation configurations,
and power analysis results.
"""

from dataclasses import dataclass, field
from enum import Enum
import math


class DysbiosisType(str, Enum):
    """Types of dysbiosis to simulate."""

    ALPHA_DIVERSITY = "alpha_diversity"  # Shannon/Simpson reduction
    BETA_DIVERSITY = "beta_diversity"  # Bray-Curtis shift
    GROUP_DEPLETION = "group_depletion"  # e.g., crAss loss
    COMBINED = "combined"  # Multiple effects


class DetectionMethod(str, Enum):
    """Statistical methods for dysbiosis detection."""

    PERMANOVA = "permanova"  # Multivariate community test
    RANDOM_FOREST = "random_forest"  # ML classifier
    TTEST = "ttest"  # Per-marker univariate
    ECOLOGICAL_INDEX = "ecological_index"  # Shannon diversity comparison


class MarkerGroup(str, Enum):
    """Major phage ecological groups for markers."""

    CRASS = "crass"  # crAss-like phages
    CAUDOVIRICETES = "caudoviricetes"  # Tailed phages
    MICROVIRIDAE = "microviridae"  # Small ssDNA phages
    INOVIRIDAE = "inoviridae"  # Filamentous phages
    TEMPERATE = "temperate"  # Temperate prophages


@dataclass
class CommunityProfile:
    """A synthetic phage community profile.

    Attributes:
        sample_id: Unique sample identifier
        abundances: Marker abundances (marker_id -> relative abundance)
        state: Community state ("healthy" or "dysbiotic")
        group_id: Optional group assignment for batch effects
        metadata: Additional sample metadata
    """

    sample_id: str
    abundances: dict[str, float]
    state: str
    group_id: str = ""
    metadata: dict[str, str] = field(default_factory=dict)

    @property
    def n_markers(self) -> int:
        """Number of markers in this profile."""
        return len(self.abundances)

    @property
    def total_abundance(self) -> float:
        """Sum of all abundances."""
        return sum(self.abundances.values())

    @property
    def richness(self) -> int:
        """Number of markers with non-zero abundance."""
        return sum(1 for v in self.abundances.values() if v > 0)

    def shannon_diversity(self) -> float:
        """Calculate Shannon diversity index (H').

        H' = -sum(p_i * ln(p_i)) for all markers with p_i > 0
        """
        total = self.total_abundance
        if total == 0:
            return 0.0

        h = 0.0
        for abundance in self.abundances.values():
            if abundance > 0:
                p = abundance / total
                h -= p * math.log(p)
        return h

    def simpson_diversity(self) -> float:
        """Calculate Simpson diversity index (1-D).

        D = sum(p_i^2), returns 1-D for diversity (higher = more diverse)
        """
        total = self.total_abundance
        if total == 0:
            return 0.0

        d = 0.0
        for abundance in self.abundances.values():
            if abundance > 0:
                p = abundance / total
                d += p * p
        return 1.0 - d

    def get_abundance_vector(self, marker_order: list[str]) -> list[float]:
        """Get abundances as ordered vector.

        Args:
            marker_order: List of marker IDs defining the order

        Returns:
            List of abundances in the specified order
        """
        return [self.abundances.get(m, 0.0) for m in marker_order]

    def normalize(self) -> "CommunityProfile":
        """Return a copy with normalized (sum=1) abundances."""
        total = self.total_abundance
        if total == 0:
            return CommunityProfile(
                sample_id=self.sample_id,
                abundances=dict(self.abundances),
                state=self.state,
                group_id=self.group_id,
                metadata=dict(self.metadata),
            )

        normalized = {k: v / total for k, v in self.abundances.items()}
        return CommunityProfile(
            sample_id=self.sample_id,
            abundances=normalized,
            state=self.state,
            group_id=self.group_id,
            metadata=dict(self.metadata),
        )


@dataclass
class Cohort:
    """A study cohort with case and control samples.

    Attributes:
        name: Cohort name
        healthy_samples: Control group samples
        dysbiotic_samples: Case group samples
        marker_ids: List of marker IDs in the cohort
        dysbiosis_type: Type of dysbiosis applied
        effect_size: Effect size (Cohen's d) of dysbiosis
    """

    name: str
    healthy_samples: list[CommunityProfile]
    dysbiotic_samples: list[CommunityProfile]
    marker_ids: list[str]
    dysbiosis_type: DysbiosisType
    effect_size: float

    @property
    def n_healthy(self) -> int:
        return len(self.healthy_samples)

    @property
    def n_dysbiotic(self) -> int:
        return len(self.dysbiotic_samples)

    @property
    def n_markers(self) -> int:
        return len(self.marker_ids)

    @property
    def all_samples(self) -> list[CommunityProfile]:
        return self.healthy_samples + self.dysbiotic_samples


@dataclass
class SimulationConfig:
    """Configuration for power analysis simulation.

    Attributes:
        n_iterations: Number of Monte Carlo iterations per condition
        marker_counts: List of marker counts to test
        sample_sizes: List of sample sizes per group
        effect_sizes: List of effect sizes (Cohen's d)
        dysbiosis_types: Types of dysbiosis to simulate
        detection_methods: Detection methods to evaluate
        alpha: Significance threshold
        random_seed: Random seed for reproducibility
    """

    n_iterations: int = 1000
    marker_counts: list[int] = field(
        default_factory=lambda: [10, 25, 50, 100, 250, 500, 1000]
    )
    sample_sizes: list[int] = field(default_factory=lambda: [10, 20, 50, 100])
    effect_sizes: list[float] = field(default_factory=lambda: [0.2, 0.5, 0.8])
    dysbiosis_types: list[DysbiosisType] = field(
        default_factory=lambda: [DysbiosisType.ALPHA_DIVERSITY]
    )
    detection_methods: list[DetectionMethod] = field(
        default_factory=lambda: [DetectionMethod.PERMANOVA]
    )
    alpha: float = 0.05
    random_seed: int | None = None

    @property
    def total_conditions(self) -> int:
        """Total number of parameter combinations."""
        return (
            len(self.marker_counts)
            * len(self.sample_sizes)
            * len(self.effect_sizes)
            * len(self.dysbiosis_types)
            * len(self.detection_methods)
        )

    @property
    def total_iterations(self) -> int:
        """Total iterations across all conditions."""
        return self.total_conditions * self.n_iterations


@dataclass
class DetectionResult:
    """Result from a single detection test.

    Attributes:
        method: Detection method used
        p_value: P-value from the test
        statistic: Test statistic value
        significant: Whether result is significant at alpha
        effect_size_observed: Observed effect size (if calculable)
    """

    method: DetectionMethod
    p_value: float
    statistic: float
    significant: bool
    effect_size_observed: float = 0.0


@dataclass
class PowerResult:
    """Result from power analysis for one parameter combination.

    Attributes:
        n_markers: Number of markers tested
        sample_size: Sample size per group
        effect_size: Simulated effect size
        dysbiosis_type: Type of dysbiosis simulated
        detection_method: Detection method used
        n_iterations: Total iterations run
        n_significant: Number of significant results
        p_values: All p-values from iterations
        alpha: Significance threshold used
    """

    n_markers: int
    sample_size: int
    effect_size: float
    dysbiosis_type: DysbiosisType
    detection_method: DetectionMethod
    n_iterations: int
    n_significant: int
    p_values: list[float] = field(default_factory=list)
    alpha: float = 0.05

    @property
    def power(self) -> float:
        """Statistical power (proportion of significant results)."""
        if self.n_iterations == 0:
            return 0.0
        return self.n_significant / self.n_iterations

    @property
    def power_percent(self) -> float:
        """Power as percentage."""
        return self.power * 100

    @property
    def power_ci_lower(self) -> float:
        """Lower 95% CI for power (Wilson score interval)."""
        return self._wilson_ci()[0]

    @property
    def power_ci_upper(self) -> float:
        """Upper 95% CI for power (Wilson score interval)."""
        return self._wilson_ci()[1]

    def _wilson_ci(self, z: float = 1.96) -> tuple[float, float]:
        """Calculate Wilson score confidence interval for proportion."""
        n = self.n_iterations
        if n == 0:
            return (0.0, 1.0)

        p = self.power
        denominator = 1 + z * z / n
        center = p + z * z / (2 * n)
        margin = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))

        lower = max(0.0, (center - margin) / denominator)
        upper = min(1.0, (center + margin) / denominator)
        return (lower, upper)

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON serialization."""
        return {
            "n_markers": self.n_markers,
            "sample_size": self.sample_size,
            "effect_size": self.effect_size,
            "dysbiosis_type": self.dysbiosis_type.value,
            "detection_method": self.detection_method.value,
            "n_iterations": self.n_iterations,
            "n_significant": self.n_significant,
            "power": self.power,
            "power_ci_lower": self.power_ci_lower,
            "power_ci_upper": self.power_ci_upper,
            "alpha": self.alpha,
        }


@dataclass
class PowerReport:
    """Full power analysis report.

    Attributes:
        config: Simulation configuration used
        results: List of power results for each condition
        runtime_seconds: Total runtime in seconds
    """

    config: SimulationConfig
    results: list[PowerResult]
    runtime_seconds: float = 0.0

    @property
    def n_conditions(self) -> int:
        return len(self.results)

    def filter_results(
        self,
        n_markers: int | None = None,
        sample_size: int | None = None,
        effect_size: float | None = None,
        dysbiosis_type: DysbiosisType | None = None,
        detection_method: DetectionMethod | None = None,
    ) -> list[PowerResult]:
        """Filter results by parameters."""
        filtered = self.results
        if n_markers is not None:
            filtered = [r for r in filtered if r.n_markers == n_markers]
        if sample_size is not None:
            filtered = [r for r in filtered if r.sample_size == sample_size]
        if effect_size is not None:
            filtered = [r for r in filtered if r.effect_size == effect_size]
        if dysbiosis_type is not None:
            filtered = [r for r in filtered if r.dysbiosis_type == dysbiosis_type]
        if detection_method is not None:
            filtered = [r for r in filtered if r.detection_method == detection_method]
        return filtered

    def get_minimum_markers_for_power(
        self,
        target_power: float = 0.8,
        sample_size: int | None = None,
        effect_size: float | None = None,
    ) -> int | None:
        """Find minimum markers needed to achieve target power."""
        filtered = self.results
        if sample_size is not None:
            filtered = [r for r in filtered if r.sample_size == sample_size]
        if effect_size is not None:
            filtered = [r for r in filtered if r.effect_size == effect_size]

        # Sort by marker count
        sorted_results = sorted(filtered, key=lambda r: r.n_markers)

        for result in sorted_results:
            if result.power >= target_power:
                return result.n_markers
        return None

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON serialization."""
        return {
            "config": {
                "n_iterations": self.config.n_iterations,
                "marker_counts": self.config.marker_counts,
                "sample_sizes": self.config.sample_sizes,
                "effect_sizes": self.config.effect_sizes,
                "dysbiosis_types": [d.value for d in self.config.dysbiosis_types],
                "detection_methods": [m.value for m in self.config.detection_methods],
                "alpha": self.config.alpha,
            },
            "results": [r.to_dict() for r in self.results],
            "runtime_seconds": self.runtime_seconds,
        }

    @classmethod
    def from_dict(cls, data: dict) -> "PowerReport":
        """Create from dictionary (JSON deserialization)."""
        config = SimulationConfig(
            n_iterations=data["config"]["n_iterations"],
            marker_counts=data["config"]["marker_counts"],
            sample_sizes=data["config"]["sample_sizes"],
            effect_sizes=data["config"]["effect_sizes"],
            dysbiosis_types=[
                DysbiosisType(d) for d in data["config"]["dysbiosis_types"]
            ],
            detection_methods=[
                DetectionMethod(m) for m in data["config"]["detection_methods"]
            ],
            alpha=data["config"]["alpha"],
        )

        results = []
        for r in data["results"]:
            results.append(
                PowerResult(
                    n_markers=r["n_markers"],
                    sample_size=r["sample_size"],
                    effect_size=r["effect_size"],
                    dysbiosis_type=DysbiosisType(r["dysbiosis_type"]),
                    detection_method=DetectionMethod(r["detection_method"]),
                    n_iterations=r["n_iterations"],
                    n_significant=r["n_significant"],
                    alpha=r["alpha"],
                )
            )

        return cls(
            config=config,
            results=results,
            runtime_seconds=data.get("runtime_seconds", 0.0),
        )


@dataclass
class ValidationResult:
    """Result from probe validation against a database.

    Attributes:
        hallmark_id: Hallmark gene ID
        database: Database validated against
        total_sequences: Total sequences in database for this hallmark
        sequences_covered: Sequences matching at least one probe
        coverage_rate: Proportion of sequences covered
        gaps: Sequences not covered by any probe
    """

    hallmark_id: str
    database: str
    total_sequences: int
    sequences_covered: int
    coverage_rate: float
    gaps: list[str] = field(default_factory=list)

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON serialization."""
        return {
            "hallmark_id": self.hallmark_id,
            "database": self.database,
            "total_sequences": self.total_sequences,
            "sequences_covered": self.sequences_covered,
            "coverage_rate": self.coverage_rate,
            "n_gaps": len(self.gaps),
        }


@dataclass
class ValidationReport:
    """Full validation report for a probe panel.

    Attributes:
        panel_name: Name of the probe panel
        database: Database validated against
        results: Validation results for each hallmark
        overall_coverage: Overall coverage rate
    """

    panel_name: str
    database: str
    results: list[ValidationResult]

    @property
    def overall_coverage(self) -> float:
        """Calculate overall coverage rate across all hallmarks."""
        total_seqs = sum(r.total_sequences for r in self.results)
        covered_seqs = sum(r.sequences_covered for r in self.results)
        if total_seqs == 0:
            return 0.0
        return covered_seqs / total_seqs

    @property
    def n_hallmarks(self) -> int:
        return len(self.results)

    @property
    def hallmarks_with_gaps(self) -> int:
        return sum(1 for r in self.results if r.gaps)

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON serialization."""
        return {
            "panel_name": self.panel_name,
            "database": self.database,
            "n_hallmarks": self.n_hallmarks,
            "overall_coverage": self.overall_coverage,
            "results": [r.to_dict() for r in self.results],
        }

"""Power analysis for dysbiosis detection.

Monte Carlo simulation to determine the number of markers needed
to reliably detect phage dysbiosis at various effect sizes.
"""

import json
import time
from pathlib import Path
from typing import Callable

import numpy as np

from .community import generate_study_cohort, subsample_markers
from .config import (
    DEFAULT_ALPHA,
    DEFAULT_EFFECT_SIZES,
    DEFAULT_MARKER_COUNTS,
    DEFAULT_SAMPLE_SIZES,
    POWER_TARGET_MINIMUM,
    QUICK_RUN_PARAMS,
)
from .detection import detect_dysbiosis
from .models import (
    Cohort,
    DetectionMethod,
    DetectionResult,
    DysbiosisType,
    PowerReport,
    PowerResult,
    SimulationConfig,
)


def run_single_iteration(
    n_markers: int,
    sample_size: int,
    effect_size: float,
    dysbiosis_type: DysbiosisType,
    detection_method: DetectionMethod,
    alpha: float = DEFAULT_ALPHA,
    random_seed: int | None = None,
    quick_detection: bool = False,
) -> DetectionResult:
    """Run a single Monte Carlo iteration.

    Generates a cohort and tests for dysbiosis detection.

    Args:
        n_markers: Number of markers in the panel
        sample_size: Number of samples per group
        effect_size: Effect size (Cohen's d) for dysbiosis
        dysbiosis_type: Type of dysbiosis to simulate
        detection_method: Statistical method for detection
        alpha: Significance threshold
        random_seed: Random seed for reproducibility
        quick_detection: Use fewer permutations for speed

    Returns:
        DetectionResult from the statistical test
    """
    # Generate cohort
    cohort = generate_study_cohort(
        n_healthy=sample_size,
        n_dysbiotic=sample_size,
        n_markers=n_markers,
        dysbiosis_type=dysbiosis_type,
        effect_size=effect_size,
        random_seed=random_seed,
    )

    # Run detection
    result = detect_dysbiosis(
        cohort,
        method=detection_method,
        alpha=alpha,
        quick=quick_detection,
    )

    return result


def calculate_power(
    n_markers: int,
    sample_size: int,
    effect_size: float,
    dysbiosis_type: DysbiosisType,
    detection_method: DetectionMethod,
    n_iterations: int = 1000,
    alpha: float = DEFAULT_ALPHA,
    random_seed: int | None = None,
    quick_detection: bool = False,
    progress_callback: Callable[[int, int], None] | None = None,
) -> PowerResult:
    """Calculate statistical power for a parameter combination.

    Args:
        n_markers: Number of markers in the panel
        sample_size: Number of samples per group
        effect_size: Effect size (Cohen's d)
        dysbiosis_type: Type of dysbiosis
        detection_method: Detection method
        n_iterations: Number of Monte Carlo iterations
        alpha: Significance threshold
        random_seed: Base random seed
        quick_detection: Use fewer permutations
        progress_callback: Optional callback(current, total) for progress

    Returns:
        PowerResult with power estimate and p-values
    """
    rng = np.random.default_rng(random_seed)
    p_values = []
    n_significant = 0

    for i in range(n_iterations):
        # Generate unique seed for each iteration
        iter_seed = int(rng.integers(0, 2**31))

        result = run_single_iteration(
            n_markers=n_markers,
            sample_size=sample_size,
            effect_size=effect_size,
            dysbiosis_type=dysbiosis_type,
            detection_method=detection_method,
            alpha=alpha,
            random_seed=iter_seed,
            quick_detection=quick_detection,
        )

        p_values.append(result.p_value)
        if result.significant:
            n_significant += 1

        if progress_callback:
            progress_callback(i + 1, n_iterations)

    return PowerResult(
        n_markers=n_markers,
        sample_size=sample_size,
        effect_size=effect_size,
        dysbiosis_type=dysbiosis_type,
        detection_method=detection_method,
        n_iterations=n_iterations,
        n_significant=n_significant,
        p_values=p_values,
        alpha=alpha,
    )


def run_power_study(
    config: SimulationConfig,
    quick_detection: bool = False,
    progress_callback: Callable[[str, int, int], None] | None = None,
) -> PowerReport:
    """Run full factorial power analysis study.

    Args:
        config: Simulation configuration
        quick_detection: Use fewer permutations
        progress_callback: Optional callback(description, current, total)

    Returns:
        PowerReport with results for all parameter combinations
    """
    start_time = time.time()
    results: list[PowerResult] = []

    total_conditions = config.total_conditions
    condition_idx = 0

    rng = np.random.default_rng(config.random_seed)

    for n_markers in config.marker_counts:
        for sample_size in config.sample_sizes:
            for effect_size in config.effect_sizes:
                for dysbiosis_type in config.dysbiosis_types:
                    for detection_method in config.detection_methods:
                        condition_idx += 1

                        if progress_callback:
                            desc = (
                                f"markers={n_markers}, n={sample_size}, "
                                f"d={effect_size}, {detection_method.value}"
                            )
                            progress_callback(desc, condition_idx, total_conditions)

                        # Generate seed for this condition
                        condition_seed = int(rng.integers(0, 2**31))

                        result = calculate_power(
                            n_markers=n_markers,
                            sample_size=sample_size,
                            effect_size=effect_size,
                            dysbiosis_type=dysbiosis_type,
                            detection_method=detection_method,
                            n_iterations=config.n_iterations,
                            alpha=config.alpha,
                            random_seed=condition_seed,
                            quick_detection=quick_detection,
                        )

                        results.append(result)

    runtime = time.time() - start_time

    return PowerReport(
        config=config,
        results=results,
        runtime_seconds=runtime,
    )


def run_quick_power_study(
    random_seed: int | None = None,
    progress_callback: Callable[[str, int, int], None] | None = None,
) -> PowerReport:
    """Run a quick power study with reduced parameters.

    Useful for testing and development.

    Args:
        random_seed: Random seed for reproducibility
        progress_callback: Optional progress callback

    Returns:
        PowerReport with quick study results
    """
    config = SimulationConfig(
        n_iterations=QUICK_RUN_PARAMS["n_iterations"],
        marker_counts=QUICK_RUN_PARAMS["marker_counts"],
        sample_sizes=QUICK_RUN_PARAMS["sample_sizes"],
        effect_sizes=QUICK_RUN_PARAMS["effect_sizes"],
        dysbiosis_types=[DysbiosisType.ALPHA_DIVERSITY],
        detection_methods=[DetectionMethod.PERMANOVA],
        alpha=DEFAULT_ALPHA,
        random_seed=random_seed,
    )

    return run_power_study(
        config,
        quick_detection=True,
        progress_callback=progress_callback,
    )


def save_power_report(report: PowerReport, filepath: str | Path) -> None:
    """Save power report to JSON file.

    Args:
        report: Power report to save
        filepath: Output file path
    """
    filepath = Path(filepath)
    with open(filepath, "w") as f:
        json.dump(report.to_dict(), f, indent=2)


def load_power_report(filepath: str | Path) -> PowerReport:
    """Load power report from JSON file.

    Args:
        filepath: Input file path

    Returns:
        PowerReport loaded from file
    """
    filepath = Path(filepath)
    with open(filepath) as f:
        data = json.load(f)
    return PowerReport.from_dict(data)


def generate_power_table(
    report: PowerReport,
    sample_size: int | None = None,
    detection_method: DetectionMethod | None = None,
) -> list[dict]:
    """Generate power table from report.

    Args:
        report: Power report
        sample_size: Filter by sample size
        detection_method: Filter by detection method

    Returns:
        List of dictionaries with power table data
    """
    results = report.filter_results(
        sample_size=sample_size,
        detection_method=detection_method,
    )

    table = []
    for r in sorted(results, key=lambda x: (x.n_markers, x.effect_size)):
        table.append({
            "markers": r.n_markers,
            "n_per_group": r.sample_size,
            "effect_size": r.effect_size,
            "method": r.detection_method.value,
            "power": r.power,
            "power_pct": f"{r.power_percent:.0f}%",
            "ci_lower": r.power_ci_lower,
            "ci_upper": r.power_ci_upper,
            "ci_str": f"({r.power_ci_lower:.0%}-{r.power_ci_upper:.0%})",
        })

    return table


def find_minimum_markers(
    report: PowerReport,
    target_power: float = POWER_TARGET_MINIMUM,
    sample_size: int | None = None,
    effect_size: float | None = None,
    detection_method: DetectionMethod | None = None,
) -> dict:
    """Find minimum markers needed to achieve target power.

    Args:
        report: Power report
        target_power: Target power (default 0.80)
        sample_size: Filter by sample size
        effect_size: Filter by effect size
        detection_method: Filter by detection method

    Returns:
        Dictionary with minimum marker recommendations
    """
    results = report.filter_results(
        sample_size=sample_size,
        effect_size=effect_size,
        detection_method=detection_method,
    )

    if not results:
        return {"error": "No matching results found"}

    # Group by effect size
    by_effect: dict[float, list[PowerResult]] = {}
    for r in results:
        if r.effect_size not in by_effect:
            by_effect[r.effect_size] = []
        by_effect[r.effect_size].append(r)

    recommendations = {}
    for effect, effect_results in sorted(by_effect.items()):
        # Sort by marker count
        sorted_results = sorted(effect_results, key=lambda x: x.n_markers)

        # Find minimum markers achieving target power
        min_markers = None
        achieved_power = None
        for r in sorted_results:
            if r.power >= target_power:
                min_markers = r.n_markers
                achieved_power = r.power
                break

        if min_markers is not None:
            recommendations[f"effect_{effect}"] = {
                "effect_size": effect,
                "minimum_markers": min_markers,
                "achieved_power": achieved_power,
                "target_power": target_power,
            }
        else:
            # Target not achieved
            best = max(sorted_results, key=lambda x: x.power)
            recommendations[f"effect_{effect}"] = {
                "effect_size": effect,
                "minimum_markers": None,
                "best_markers": best.n_markers,
                "best_power": best.power,
                "target_power": target_power,
                "note": "Target power not achieved with tested marker counts",
            }

    return {
        "target_power": target_power,
        "sample_size": sample_size,
        "recommendations": recommendations,
    }


def summarize_power_report(report: PowerReport) -> dict:
    """Generate summary statistics from power report.

    Args:
        report: Power report

    Returns:
        Dictionary with summary statistics
    """
    results = report.results

    # Overall statistics
    powers = [r.power for r in results]

    # Find configurations achieving 80% power
    achieving_80 = [r for r in results if r.power >= 0.80]

    # Minimum markers by effect size (for medium sample size)
    medium_sample = sorted(report.config.sample_sizes)[len(report.config.sample_sizes) // 2]
    min_markers_by_effect = {}
    for effect in report.config.effect_sizes:
        filtered = [r for r in results if r.effect_size == effect and r.sample_size == medium_sample]
        sorted_filtered = sorted(filtered, key=lambda x: x.n_markers)
        for r in sorted_filtered:
            if r.power >= 0.80:
                min_markers_by_effect[effect] = r.n_markers
                break

    return {
        "n_conditions": report.n_conditions,
        "n_iterations_per_condition": report.config.n_iterations,
        "total_iterations": report.config.total_iterations,
        "runtime_seconds": report.runtime_seconds,
        "power_range": {
            "min": min(powers),
            "max": max(powers),
            "mean": sum(powers) / len(powers),
        },
        "configurations_achieving_80_power": len(achieving_80),
        "minimum_markers_for_80_power": min_markers_by_effect,
        "sample_size_used": medium_sample,
    }

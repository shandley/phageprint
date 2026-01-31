"""Probe generation for hybrid capture.

This module generates hybridization probes from hallmark gene
cluster representatives for targeted capture of phage sequences.
"""

from pathlib import Path

from phageprint.diversity import (
    DiversityMetrics,
    SequenceRecord,
    analyze_hallmark_diversity,
    assess_feasibility,
    cluster_sequences,
)
from phageprint.hallmarks import (
    HallmarkGene,
    HallmarkPanel,
    get_hallmark,
    get_panel,
)

from .models import (
    DesignConfig,
    Probe,
    ProbePanel,
    ProbeSet,
    ProbeType,
)


def generate_probes_for_hallmark(
    hallmark: HallmarkGene | str,
    config: DesignConfig | None = None,
    max_sequences: int = 500,
    data_dir: Path | None = None,
) -> ProbeSet:
    """Generate probes for a single hallmark gene.

    Args:
        hallmark: HallmarkGene object or ID
        config: Design configuration
        max_sequences: Maximum sequences to analyze
        data_dir: Optional data directory

    Returns:
        ProbeSet with probes for this hallmark
    """
    if config is None:
        config = DesignConfig()

    if isinstance(hallmark, str):
        hallmark_obj = get_hallmark(hallmark)
        if hallmark_obj is None:
            return ProbeSet(hallmark_id=hallmark)
        hallmark = hallmark_obj

    # Get diversity metrics (includes clustering)
    metrics = analyze_hallmark_diversity(
        hallmark,
        data_dir=data_dir,
        max_sequences=max_sequences,
    )

    if metrics.total_sequences == 0:
        return ProbeSet(hallmark_id=hallmark.id)

    # Get clustering at 80% identity
    clustering = metrics.clustering_80
    if clustering is None:
        return ProbeSet(hallmark_id=hallmark.id)

    # Generate probes from cluster representatives
    probes = []
    for cluster in clustering.clusters:
        rep = cluster.representative

        # Generate probe(s) from this representative
        cluster_probes = _generate_probes_from_sequence(
            rep,
            hallmark.id,
            cluster.cluster_id,
            config,
        )
        probes.extend(cluster_probes)

    # Calculate coverage
    coverage = len(probes) / metrics.total_sequences if metrics.total_sequences > 0 else 0.0

    return ProbeSet(
        hallmark_id=hallmark.id,
        probes=probes,
        probe_type=config.probe_type,
        target_length=config.target_length,
        coverage=coverage,
    )


def _generate_probes_from_sequence(
    seq_record: SequenceRecord,
    hallmark_id: str,
    cluster_id: int,
    config: DesignConfig,
) -> list[Probe]:
    """Generate probe(s) from a single sequence.

    For protein sequences, we take the full sequence as the probe
    (to be reverse-translated or used directly depending on workflow).

    Args:
        seq_record: Source sequence
        hallmark_id: Hallmark ID
        cluster_id: Cluster ID
        config: Design configuration

    Returns:
        List of Probe objects
    """
    probes = []
    sequence = seq_record.sequence

    if config.probe_type == ProbeType.TILING:
        # Generate tiling probes across the sequence
        step = config.target_length - config.tiling_overlap
        for i in range(0, len(sequence) - config.min_length + 1, step):
            end = min(i + config.target_length, len(sequence))
            probe_seq = sequence[i:end]

            if len(probe_seq) >= config.min_length:
                probe = Probe(
                    probe_id=f"{hallmark_id}_c{cluster_id}_p{len(probes)}",
                    sequence=probe_seq,
                    hallmark_id=hallmark_id,
                    cluster_id=cluster_id,
                    source_seq_id=seq_record.seq_id,
                    start=i,
                    end=end,
                )
                probes.append(probe)

    else:
        # Single probe per cluster (HYBRIDIZATION or CENTERED)
        # For protein sequences, use the full sequence or a central region
        if len(sequence) <= config.max_length:
            # Use full sequence
            probe_seq = sequence
            start = 0
        else:
            # Take central region
            center = len(sequence) // 2
            half_len = config.target_length // 2
            start = max(0, center - half_len)
            end = min(len(sequence), start + config.target_length)
            probe_seq = sequence[start:end]

        probe = Probe(
            probe_id=f"{hallmark_id}_c{cluster_id}",
            sequence=probe_seq,
            hallmark_id=hallmark_id,
            cluster_id=cluster_id,
            source_seq_id=seq_record.seq_id,
            start=start,
            end=start + len(probe_seq),
        )
        probes.append(probe)

    return probes


def generate_probe_panel(
    panel: HallmarkPanel | str = "core",
    config: DesignConfig | None = None,
    max_sequences_per_hallmark: int = 500,
    data_dir: Path | None = None,
) -> ProbePanel:
    """Generate a complete probe panel for a hallmark panel.

    Args:
        panel: HallmarkPanel object or panel name
        config: Design configuration
        max_sequences_per_hallmark: Max sequences per hallmark
        data_dir: Optional data directory

    Returns:
        ProbePanel with all probes
    """
    if config is None:
        config = DesignConfig()

    if isinstance(panel, str):
        panel = get_panel(panel)

    probe_sets = []
    for hallmark in panel.hallmarks:
        probe_set = generate_probes_for_hallmark(
            hallmark,
            config=config,
            max_sequences=max_sequences_per_hallmark,
            data_dir=data_dir,
        )
        probe_sets.append(probe_set)

    return ProbePanel(
        name=f"{panel.name}_probes",
        description=f"Hybridization probes for {panel.name} hallmark panel",
        probe_sets=probe_sets,
        probe_type=config.probe_type,
        target_length=config.target_length,
    )


def estimate_panel_size(
    panel: HallmarkPanel | str = "core",
    identity_threshold: float = 0.8,
    max_sequences_per_hallmark: int = 500,
    data_dir: Path | None = None,
) -> dict:
    """Estimate probe panel size without generating probes.

    Useful for quick assessment of panel complexity.

    Args:
        panel: HallmarkPanel or panel name
        identity_threshold: Clustering threshold
        max_sequences_per_hallmark: Max sequences per hallmark
        data_dir: Optional data directory

    Returns:
        Dictionary with size estimates
    """
    if isinstance(panel, str):
        panel = get_panel(panel)

    estimates = {
        "panel_name": panel.name,
        "hallmarks": [],
        "total_clusters": 0,
        "total_probes_estimated": 0,
    }

    for hallmark in panel.hallmarks:
        metrics = analyze_hallmark_diversity(
            hallmark,
            data_dir=data_dir,
            max_sequences=max_sequences_per_hallmark,
        )

        clustering = metrics.clustering_80
        num_clusters = clustering.num_clusters if clustering else 0

        estimates["hallmarks"].append({
            "id": hallmark.id,
            "sequences": metrics.total_sequences,
            "clusters": num_clusters,
        })
        estimates["total_clusters"] += num_clusters

    # Estimate 1 probe per cluster
    estimates["total_probes_estimated"] = estimates["total_clusters"]

    return estimates


def filter_probes(
    panel: ProbePanel,
    min_length: int = 80,
    max_length: int = 200,
    remove_duplicates: bool = True,
) -> ProbePanel:
    """Filter probes based on criteria.

    Args:
        panel: Input probe panel
        min_length: Minimum probe length
        max_length: Maximum probe length
        remove_duplicates: Remove duplicate sequences

    Returns:
        Filtered ProbePanel
    """
    seen_sequences = set()
    filtered_sets = []

    for probe_set in panel.probe_sets:
        filtered_probes = []

        for probe in probe_set.probes:
            # Length filter
            if probe.length < min_length or probe.length > max_length:
                continue

            # Duplicate filter
            if remove_duplicates:
                if probe.sequence in seen_sequences:
                    continue
                seen_sequences.add(probe.sequence)

            filtered_probes.append(probe)

        filtered_sets.append(ProbeSet(
            hallmark_id=probe_set.hallmark_id,
            probes=filtered_probes,
            probe_type=probe_set.probe_type,
            target_length=probe_set.target_length,
            coverage=probe_set.coverage,
        ))

    return ProbePanel(
        name=panel.name,
        description=panel.description,
        probe_sets=filtered_sets,
        probe_type=panel.probe_type,
        target_length=panel.target_length,
    )


def calculate_probe_stats(panel: ProbePanel) -> dict:
    """Calculate statistics for a probe panel.

    Args:
        panel: Probe panel

    Returns:
        Dictionary with statistics
    """
    all_lengths = []
    all_gc = []

    for probe_set in panel.probe_sets:
        for probe in probe_set.probes:
            all_lengths.append(probe.length)
            if probe.gc_content > 0:
                all_gc.append(probe.gc_content)

    if not all_lengths:
        return {
            "total_probes": 0,
            "total_hallmarks": panel.total_hallmarks,
        }

    return {
        "total_probes": panel.total_probes,
        "total_hallmarks": panel.total_hallmarks,
        "total_length": sum(all_lengths),
        "avg_length": sum(all_lengths) / len(all_lengths),
        "min_length": min(all_lengths),
        "max_length": max(all_lengths),
        "avg_gc": sum(all_gc) / len(all_gc) if all_gc else None,
        "probes_per_hallmark": {
            ps.hallmark_id: ps.num_probes for ps in panel.probe_sets
        },
    }

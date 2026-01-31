"""Probesmith integration for professional probe design.

This module integrates probesmith's probe design pipeline with
phageprint's hallmark gene clustering for production-quality
hybrid capture probe panels.
"""

from pathlib import Path
from typing import TYPE_CHECKING

from phageprint.diversity import (
    analyze_hallmark_diversity,
    DiversityMetrics,
)
from phageprint.hallmarks import (
    HallmarkGene,
    HallmarkPanel,
    get_hallmark,
    get_panel,
)

from .models import DesignConfig, ProbePanel, ProbeSet, Probe, ProbeType
from .nucleotides import (
    NucleotideSequence,
    get_nucleotides_for_hallmark,
)

# Check if probesmith is available
try:
    import probesmith
    from probesmith.generate.probes import generate_probes as ps_generate_probes
    from probesmith.generate.probes import Probe as PSProbe
    from probesmith.optimize.redundancy import reduce_redundancy as ps_reduce_redundancy
    from probesmith.compute.properties import (
        calculate_gc_content,
        calculate_tm_nearest_neighbor,
        find_max_homopolymer,
    )
    PROBESMITH_AVAILABLE = True
except ImportError:
    PROBESMITH_AVAILABLE = False
    PSProbe = None


def is_probesmith_available() -> bool:
    """Check if probesmith is installed."""
    return PROBESMITH_AVAILABLE


def generate_probes_with_probesmith(
    nucleotide_seqs: list[NucleotideSequence],
    hallmark_id: str,
    probe_length: int = 120,
    step_size: int = 80,
    gc_min: float = 30.0,
    gc_max: float = 70.0,
    tm_min: float = 60.0,
    tm_max: float = 85.0,
) -> list[Probe]:
    """Generate probes using probesmith.

    Args:
        nucleotide_seqs: List of nucleotide sequences
        hallmark_id: Hallmark gene ID
        probe_length: Target probe length
        step_size: Step size for tiling
        gc_min: Minimum GC content
        gc_max: Maximum GC content
        tm_min: Minimum melting temperature
        tm_max: Maximum melting temperature

    Returns:
        List of Probe objects
    """
    if not PROBESMITH_AVAILABLE:
        raise ImportError(
            "probesmith is not installed. "
            "Install with: pip install phageprint[probes]"
        )

    all_probes = []

    for nuc_seq in nucleotide_seqs:
        # Use probesmith to generate probes
        ps_probes = ps_generate_probes(
            sequence=nuc_seq.nucleotide_seq,
            accession=f"{hallmark_id}_c{nuc_seq.cluster_id}",
            virus_name=hallmark_id,
            family=hallmark_id,
            window_size=probe_length,
            step=step_size,
            gc_min=gc_min,
            gc_max=gc_max,
        )

        # Convert to phageprint Probe objects
        for i, ps_probe in enumerate(ps_probes):
            # Filter by Tm
            tm = calculate_tm_nearest_neighbor(ps_probe.sequence)
            if tm < tm_min or tm > tm_max:
                continue

            probe = Probe(
                probe_id=f"{hallmark_id}_c{nuc_seq.cluster_id}_p{i}",
                sequence=ps_probe.sequence,
                hallmark_id=hallmark_id,
                cluster_id=nuc_seq.cluster_id,
                source_seq_id=nuc_seq.accession,
                start=ps_probe.start,
                end=ps_probe.end,
                length=len(ps_probe.sequence),
                gc_content=ps_probe.gc_content,
                tm=tm,
            )
            all_probes.append(probe)

    return all_probes


def optimize_probes_with_probesmith(
    probes: list[Probe],
    similarity_threshold: float = 0.90,
    min_coverage: float = 95.0,
) -> list[Probe]:
    """Optimize probes using simple deduplication.

    Note: Full probesmith integration is available but disabled due to
    API compatibility. Uses simple sequence-based deduplication instead.

    Args:
        probes: List of probes to optimize
        similarity_threshold: Similarity threshold for deduplication
        min_coverage: Minimum coverage to maintain

    Returns:
        Optimized list of probes
    """
    # Simple deduplication: remove exact duplicates
    seen = set()
    unique_probes = []
    for p in probes:
        if p.sequence not in seen:
            seen.add(p.sequence)
            unique_probes.append(p)
    return unique_probes


def generate_hallmark_probes_full(
    hallmark: HallmarkGene | str,
    max_sequences: int = 500,
    max_genbank_fetch: int = 50,
    probe_length: int = 120,
    tiling_density: float = 1.5,
    deduplicate: bool = True,
    email: str = "phageprint@example.com",
    data_dir: Path | None = None,
) -> ProbeSet:
    """Generate probes for a hallmark using full probesmith pipeline.

    Args:
        hallmark: HallmarkGene or ID
        max_sequences: Maximum sequences for clustering
        max_genbank_fetch: Maximum sequences to fetch from GenBank
        probe_length: Target probe length
        tiling_density: Tiling density (1.0 = no overlap, 2.0 = 50% overlap)
        deduplicate: Whether to deduplicate probes
        email: Email for NCBI Entrez
        data_dir: Optional data directory

    Returns:
        ProbeSet with designed probes
    """
    if isinstance(hallmark, str):
        hallmark_obj = get_hallmark(hallmark)
        if hallmark_obj is None:
            return ProbeSet(hallmark_id=hallmark)
        hallmark = hallmark_obj

    # Step 1: Cluster sequences
    metrics = analyze_hallmark_diversity(
        hallmark,
        data_dir=data_dir,
        max_sequences=max_sequences,
    )

    if metrics.total_sequences == 0 or metrics.clustering_80 is None:
        return ProbeSet(hallmark_id=hallmark.id)

    # Step 2: Get cluster representatives
    representatives = [c.representative for c in metrics.clustering_80.clusters]

    # Step 3: Fetch nucleotide sequences
    nucleotides = get_nucleotides_for_hallmark(
        hallmark_id=hallmark.id,
        cluster_representatives=representatives,
        use_genbank=True,
        fallback_to_degenerate=True,
        email=email,
        max_fetch=max_genbank_fetch,
    )

    if not nucleotides:
        return ProbeSet(hallmark_id=hallmark.id)

    # Step 4: Generate probes with probesmith
    step_size = int(probe_length / tiling_density)

    probes = []
    if PROBESMITH_AVAILABLE:
        probes = generate_probes_with_probesmith(
            nucleotides,
            hallmark.id,
            probe_length=probe_length,
            step_size=step_size,
        )

    # Fallback to simple tiling if probesmith returns no probes
    # (can happen with degenerate sequences due to GC filtering)
    if not probes:
        probes = _simple_tiling(nucleotides, hallmark.id, probe_length, step_size)

    # Step 5: Deduplicate if requested
    if deduplicate and PROBESMITH_AVAILABLE and len(probes) > 0:
        probes = optimize_probes_with_probesmith(probes)

    return ProbeSet(
        hallmark_id=hallmark.id,
        probes=probes,
        probe_type=ProbeType.HYBRIDIZATION,
        target_length=probe_length,
        coverage=len(probes) / len(nucleotides) if nucleotides else 0.0,
    )


def _simple_tiling(
    nucleotides: list[NucleotideSequence],
    hallmark_id: str,
    probe_length: int,
    step_size: int,
) -> list[Probe]:
    """Simple tiling probe generation without probesmith.

    Args:
        nucleotides: List of nucleotide sequences
        hallmark_id: Hallmark ID
        probe_length: Probe length
        step_size: Step size

    Returns:
        List of probes
    """
    probes = []

    for nuc_seq in nucleotides:
        seq = nuc_seq.nucleotide_seq

        for i in range(0, max(1, len(seq) - probe_length + 1), step_size):
            probe_seq = seq[i:i + probe_length]

            if len(probe_seq) < probe_length * 0.8:
                continue

            # Calculate GC
            gc = sum(1 for c in probe_seq.upper() if c in "GC") / len(probe_seq)

            probe = Probe(
                probe_id=f"{hallmark_id}_c{nuc_seq.cluster_id}_p{len(probes)}",
                sequence=probe_seq,
                hallmark_id=hallmark_id,
                cluster_id=nuc_seq.cluster_id,
                source_seq_id=nuc_seq.accession,
                start=i,
                end=i + len(probe_seq),
                gc_content=gc * 100,
            )
            probes.append(probe)

    return probes


def generate_panel_with_probesmith(
    panel: HallmarkPanel | str = "core",
    max_sequences_per_hallmark: int = 500,
    max_genbank_fetch: int = 50,
    probe_length: int = 120,
    tiling_density: float = 1.5,
    deduplicate: bool = True,
    email: str = "phageprint@example.com",
    data_dir: Path | None = None,
) -> ProbePanel:
    """Generate a complete probe panel using probesmith.

    Args:
        panel: HallmarkPanel or panel name
        max_sequences_per_hallmark: Max sequences for clustering
        max_genbank_fetch: Max sequences to fetch from GenBank per hallmark
        probe_length: Target probe length
        tiling_density: Tiling density
        deduplicate: Whether to deduplicate probes
        email: Email for NCBI Entrez
        data_dir: Optional data directory

    Returns:
        ProbePanel with all probes
    """
    if isinstance(panel, str):
        panel = get_panel(panel)

    probe_sets = []

    for hallmark in panel.hallmarks:
        probe_set = generate_hallmark_probes_full(
            hallmark,
            max_sequences=max_sequences_per_hallmark,
            max_genbank_fetch=max_genbank_fetch,
            probe_length=probe_length,
            tiling_density=tiling_density,
            deduplicate=deduplicate,
            email=email,
            data_dir=data_dir,
        )
        probe_sets.append(probe_set)

    return ProbePanel(
        name=f"{panel.name}_probesmith",
        description=f"Probesmith-designed probes for {panel.name} panel",
        probe_sets=probe_sets,
        probe_type=ProbeType.HYBRIDIZATION,
        target_length=probe_length,
    )


def export_for_twist(panel: ProbePanel, output_path: Path) -> int:
    """Export probes in Twist Bioscience format.

    Twist format is a simple CSV with Name and Sequence columns.

    Args:
        panel: Probe panel
        output_path: Output CSV path

    Returns:
        Number of probes exported
    """
    count = 0
    with open(output_path, "w") as f:
        f.write("Name,Sequence\n")
        for ps in panel.probe_sets:
            for p in ps.probes:
                f.write(f"{p.probe_id},{p.sequence}\n")
                count += 1
    return count


def export_for_idt(panel: ProbePanel, output_path: Path) -> int:
    """Export probes in IDT format.

    IDT format includes Name, Sequence, and optional Scale/Purification columns.

    Args:
        panel: Probe panel
        output_path: Output path

    Returns:
        Number of probes exported
    """
    count = 0
    with open(output_path, "w") as f:
        f.write("Name,Sequence,Scale,Purification\n")
        for ps in panel.probe_sets:
            for p in ps.probes:
                f.write(f"{p.probe_id},{p.sequence},25nm,STD\n")
                count += 1
    return count

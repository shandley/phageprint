"""Data models for probe/primer design.

This module defines the data structures for representing
designed probes and primers for hallmark gene capture.
"""

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path


class ProbeType(str, Enum):
    """Type of capture probe."""

    HYBRIDIZATION = "hybridization"  # Standard hybrid capture (80-120bp)
    TILING = "tiling"  # Overlapping probes for full coverage
    CENTERED = "centered"  # Single probe per target region


class OutputFormat(str, Enum):
    """Output format for probe sequences."""

    FASTA = "fasta"  # Standard FASTA
    TSV = "tsv"  # Tab-separated with metadata
    BED = "bed"  # BED format for genomic coordinates
    IDT = "idt"  # IDT ordering format
    TWIST = "twist"  # Twist Bioscience format


@dataclass
class Probe:
    """A single hybridization probe.

    Attributes:
        probe_id: Unique probe identifier
        sequence: Probe nucleotide or amino acid sequence
        hallmark_id: Source hallmark gene
        cluster_id: Source cluster ID
        source_seq_id: Original sequence this probe was derived from
        start: Start position in source sequence
        end: End position in source sequence
        length: Probe length
        gc_content: GC content (for DNA probes)
        tm: Melting temperature estimate
        notes: Additional notes
    """

    probe_id: str
    sequence: str
    hallmark_id: str
    cluster_id: int
    source_seq_id: str
    start: int = 0
    end: int = 0
    length: int = 0
    gc_content: float = 0.0
    tm: float = 0.0
    notes: str = ""

    def __post_init__(self):
        if self.length == 0:
            self.length = len(self.sequence)
        if self.end == 0:
            self.end = self.start + self.length

    def to_fasta(self) -> str:
        """Convert to FASTA format."""
        header = f">{self.probe_id} hallmark={self.hallmark_id} cluster={self.cluster_id}"
        return f"{header}\n{self.sequence}"

    def to_tsv_row(self) -> str:
        """Convert to TSV row."""
        return "\t".join([
            self.probe_id,
            self.hallmark_id,
            str(self.cluster_id),
            self.source_seq_id,
            str(self.start),
            str(self.end),
            str(self.length),
            f"{self.gc_content:.2f}",
            f"{self.tm:.1f}",
            self.sequence,
        ])


@dataclass
class ProbeSet:
    """A set of probes for a single hallmark gene.

    Attributes:
        hallmark_id: Hallmark gene ID
        probes: List of probes
        probe_type: Type of probes (hybridization, tiling, etc.)
        target_length: Target probe length
        coverage: Estimated coverage of sequence diversity
    """

    hallmark_id: str
    probes: list[Probe] = field(default_factory=list)
    probe_type: ProbeType = ProbeType.HYBRIDIZATION
    target_length: int = 120
    coverage: float = 0.0

    @property
    def num_probes(self) -> int:
        """Number of probes in set."""
        return len(self.probes)

    @property
    def total_length(self) -> int:
        """Total probe sequence length."""
        return sum(p.length for p in self.probes)

    @property
    def avg_length(self) -> float:
        """Average probe length."""
        if not self.probes:
            return 0.0
        return self.total_length / len(self.probes)

    def to_fasta(self) -> str:
        """Convert all probes to FASTA format."""
        return "\n".join(p.to_fasta() for p in self.probes)


@dataclass
class ProbePanel:
    """Complete probe panel for multiple hallmark genes.

    Attributes:
        name: Panel name
        description: Panel description
        probe_sets: List of probe sets, one per hallmark
        probe_type: Type of probes
        target_length: Target probe length
    """

    name: str
    description: str = ""
    probe_sets: list[ProbeSet] = field(default_factory=list)
    probe_type: ProbeType = ProbeType.HYBRIDIZATION
    target_length: int = 120

    @property
    def total_probes(self) -> int:
        """Total number of probes in panel."""
        return sum(ps.num_probes for ps in self.probe_sets)

    @property
    def total_hallmarks(self) -> int:
        """Number of hallmarks covered."""
        return len(self.probe_sets)

    @property
    def total_length(self) -> int:
        """Total probe sequence length."""
        return sum(ps.total_length for ps in self.probe_sets)

    def get_probe_set(self, hallmark_id: str) -> ProbeSet | None:
        """Get probe set for a hallmark."""
        for ps in self.probe_sets:
            if ps.hallmark_id == hallmark_id:
                return ps
        return None

    def summary(self) -> dict:
        """Generate panel summary."""
        return {
            "name": self.name,
            "description": self.description,
            "total_probes": self.total_probes,
            "total_hallmarks": self.total_hallmarks,
            "total_length_bp": self.total_length,
            "probe_type": self.probe_type.value,
            "target_length": self.target_length,
            "probes_per_hallmark": {
                ps.hallmark_id: ps.num_probes for ps in self.probe_sets
            },
        }

    def to_fasta(self) -> str:
        """Convert entire panel to FASTA format."""
        return "\n".join(ps.to_fasta() for ps in self.probe_sets)

    def to_tsv(self) -> str:
        """Convert entire panel to TSV format."""
        header = "probe_id\thallmark_id\tcluster_id\tsource_seq_id\tstart\tend\tlength\tgc_content\ttm\tsequence"
        rows = [header]
        for ps in self.probe_sets:
            for probe in ps.probes:
                rows.append(probe.to_tsv_row())
        return "\n".join(rows)

    def write(self, output_path: Path, format: OutputFormat = OutputFormat.FASTA) -> int:
        """Write panel to file.

        Args:
            output_path: Output file path
            format: Output format

        Returns:
            Number of probes written
        """
        if format == OutputFormat.FASTA:
            content = self.to_fasta()
        elif format == OutputFormat.TSV:
            content = self.to_tsv()
        else:
            content = self.to_fasta()  # Default to FASTA

        with open(output_path, "w") as f:
            f.write(content)

        return self.total_probes


@dataclass
class DesignConfig:
    """Configuration for probe design.

    Attributes:
        probe_type: Type of probes to design
        target_length: Target probe length (default 120 for hybrid capture)
        min_length: Minimum acceptable probe length
        max_length: Maximum acceptable probe length
        tiling_overlap: Overlap for tiling probes
        gc_min: Minimum GC content
        gc_max: Maximum GC content
        avoid_homopolymers: Max homopolymer length to avoid
        probes_per_cluster: Number of probes per cluster (1 for representative)
    """

    probe_type: ProbeType = ProbeType.HYBRIDIZATION
    target_length: int = 120
    min_length: int = 80
    max_length: int = 150
    tiling_overlap: int = 60
    gc_min: float = 0.30
    gc_max: float = 0.70
    avoid_homopolymers: int = 6
    probes_per_cluster: int = 1

    # For amino acid to nucleotide conversion
    use_reverse_translation: bool = False
    codon_table: str = "standard"

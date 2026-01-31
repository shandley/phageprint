"""Data models for diversity analysis."""

from dataclasses import dataclass, field
from enum import Enum
from pathlib import Path


class FeasibilityRating(str, Enum):
    """Feasibility rating for primer/probe design."""

    EXCELLENT = "excellent"  # Single primer pair likely sufficient
    GOOD = "good"  # Degenerate primers feasible
    MODERATE = "moderate"  # Multiple primer sets or probes needed
    DIFFICULT = "difficult"  # Probes recommended
    NOT_FEASIBLE = "not_feasible"  # Too diverse for capture


@dataclass
class SequenceRecord:
    """A protein or nucleotide sequence.

    Attributes:
        seq_id: Sequence identifier
        sequence: The sequence string
        description: Sequence description
        source: Source database (phrogs, pvogs)
        family_id: Protein family ID
        length: Sequence length
    """

    seq_id: str
    sequence: str
    description: str = ""
    source: str = ""
    family_id: str = ""

    @property
    def length(self) -> int:
        return len(self.sequence)

    def __str__(self) -> str:
        return f">{self.seq_id} {self.description}\n{self.sequence}"


@dataclass
class SequenceCluster:
    """A cluster of similar sequences.

    Attributes:
        cluster_id: Cluster identifier
        representative: Representative sequence
        members: All sequences in the cluster
        identity_threshold: Clustering identity threshold
    """

    cluster_id: int
    representative: SequenceRecord
    members: list[SequenceRecord] = field(default_factory=list)
    identity_threshold: float = 0.8

    @property
    def size(self) -> int:
        return len(self.members)

    def __str__(self) -> str:
        return f"Cluster {self.cluster_id}: {self.size} members @ {self.identity_threshold:.0%}"


@dataclass
class ClusteringResult:
    """Results from sequence clustering.

    Attributes:
        hallmark_id: Hallmark gene ID
        total_sequences: Total sequences analyzed
        clusters: List of sequence clusters
        identity_threshold: Identity threshold used
        singletons: Number of singleton clusters
    """

    hallmark_id: str
    total_sequences: int
    clusters: list[SequenceCluster]
    identity_threshold: float

    @property
    def num_clusters(self) -> int:
        return len(self.clusters)

    @property
    def singletons(self) -> int:
        return sum(1 for c in self.clusters if c.size == 1)

    @property
    def largest_cluster_size(self) -> int:
        if not self.clusters:
            return 0
        return max(c.size for c in self.clusters)

    @property
    def compression_ratio(self) -> float:
        """Ratio of clusters to sequences (lower = more conserved)."""
        if self.total_sequences == 0:
            return 0.0
        return self.num_clusters / self.total_sequences

    def summary(self) -> str:
        return (
            f"{self.hallmark_id}: {self.num_clusters} clusters from "
            f"{self.total_sequences} sequences @ {self.identity_threshold:.0%}"
        )


@dataclass
class ConservedRegion:
    """A conserved region within an alignment.

    Attributes:
        start: Start position (0-indexed)
        end: End position (exclusive)
        conservation_score: Average conservation score
        consensus: Consensus sequence
        length: Region length
    """

    start: int
    end: int
    conservation_score: float
    consensus: str

    @property
    def length(self) -> int:
        return self.end - self.start

    def __str__(self) -> str:
        return f"Region {self.start}-{self.end}: {self.consensus[:20]}... (score={self.conservation_score:.2f})"


@dataclass
class ConservationAnalysis:
    """Results from conservation analysis.

    Attributes:
        hallmark_id: Hallmark gene ID
        alignment_length: Length of the alignment
        position_scores: Conservation score at each position
        conserved_regions: List of conserved regions
        overall_conservation: Overall conservation score
    """

    hallmark_id: str
    alignment_length: int
    position_scores: list[float]
    conserved_regions: list[ConservedRegion]
    overall_conservation: float

    @property
    def num_conserved_regions(self) -> int:
        return len(self.conserved_regions)

    @property
    def longest_conserved_region(self) -> int:
        if not self.conserved_regions:
            return 0
        return max(r.length for r in self.conserved_regions)


@dataclass
class DiversityMetrics:
    """Diversity metrics for a hallmark gene.

    Attributes:
        hallmark_id: Hallmark gene ID
        total_sequences: Total sequences analyzed
        clustering_70: Clustering result at 70% identity
        clustering_80: Clustering result at 80% identity
        clustering_90: Clustering result at 90% identity
        conservation: Conservation analysis results
        avg_sequence_length: Average sequence length
        length_std: Standard deviation of sequence lengths
    """

    hallmark_id: str
    total_sequences: int
    clustering_70: ClusteringResult | None = None
    clustering_80: ClusteringResult | None = None
    clustering_90: ClusteringResult | None = None
    conservation: ConservationAnalysis | None = None
    avg_sequence_length: float = 0.0
    length_std: float = 0.0

    def get_clustering(self, threshold: float) -> ClusteringResult | None:
        """Get clustering result for a threshold."""
        if threshold == 0.7:
            return self.clustering_70
        elif threshold == 0.8:
            return self.clustering_80
        elif threshold == 0.9:
            return self.clustering_90
        return None


@dataclass
class FeasibilityAssessment:
    """Feasibility assessment for primer/probe design.

    Attributes:
        hallmark_id: Hallmark gene ID
        rating: Overall feasibility rating
        primer_feasible: Whether degenerate primers are feasible
        num_primer_sets: Estimated number of primer sets needed
        probe_recommended: Whether probes are recommended
        num_probes_estimated: Estimated number of probes needed
        rationale: Explanation of the assessment
        metrics: Underlying diversity metrics
    """

    hallmark_id: str
    rating: FeasibilityRating
    primer_feasible: bool
    num_primer_sets: int
    probe_recommended: bool
    num_probes_estimated: int
    rationale: str
    metrics: DiversityMetrics | None = None

    def summary(self) -> str:
        approach = "primers" if self.primer_feasible else "probes"
        count = self.num_primer_sets if self.primer_feasible else self.num_probes_estimated
        return f"{self.hallmark_id}: {self.rating.value} - {count} {approach} recommended"


@dataclass
class DiversityReport:
    """Full diversity report for a hallmark panel.

    Attributes:
        panel_name: Name of the hallmark panel
        assessments: Feasibility assessments for each hallmark
        total_hallmarks: Total hallmarks analyzed
        primer_feasible_count: Number feasible for primers
        probe_recommended_count: Number requiring probes
    """

    panel_name: str
    assessments: list[FeasibilityAssessment]

    @property
    def total_hallmarks(self) -> int:
        return len(self.assessments)

    @property
    def primer_feasible_count(self) -> int:
        return sum(1 for a in self.assessments if a.primer_feasible)

    @property
    def probe_recommended_count(self) -> int:
        return sum(1 for a in self.assessments if a.probe_recommended)

    @property
    def total_primers_needed(self) -> int:
        return sum(a.num_primer_sets for a in self.assessments if a.primer_feasible)

    @property
    def total_probes_needed(self) -> int:
        return sum(a.num_probes_estimated for a in self.assessments if a.probe_recommended)

    def by_rating(self) -> dict[FeasibilityRating, int]:
        """Count assessments by rating."""
        counts: dict[FeasibilityRating, int] = {}
        for a in self.assessments:
            counts[a.rating] = counts.get(a.rating, 0) + 1
        return counts

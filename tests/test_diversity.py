"""Tests for the diversity module."""

import pytest
from pathlib import Path

from phageprint.diversity import (
    # Models
    ClusteringResult,
    ConservationAnalysis,
    ConservedRegion,
    DiversityMetrics,
    DiversityReport,
    FeasibilityAssessment,
    FeasibilityRating,
    SequenceCluster,
    SequenceRecord,
    # Sequences
    sequence_stats,
    write_fasta,
    # Clustering
    cluster_sequences,
    cluster_at_multiple_thresholds,
    # Conservation
    calculate_position_conservation,
    find_conserved_regions,
    analyze_conservation,
    align_sequences,
    conservation_summary,
    # Feasibility
    assess_feasibility,
    analyze_hallmark_diversity,
    generate_feasibility_summary,
)


# --- Fixtures ---

@pytest.fixture
def sample_sequences():
    """Create sample sequence records for testing."""
    return [
        SequenceRecord(
            seq_id="seq1",
            sequence="MVKLTDGSTE",
            description="Test sequence 1",
            source="test",
            family_id="test_family",
        ),
        SequenceRecord(
            seq_id="seq2",
            sequence="MVKLTDGSTQ",
            description="Test sequence 2",
            source="test",
            family_id="test_family",
        ),
        SequenceRecord(
            seq_id="seq3",
            sequence="MVKLTDGSTA",
            description="Test sequence 3",
            source="test",
            family_id="test_family",
        ),
        SequenceRecord(
            seq_id="seq4",
            sequence="MVKLTDGSTV",
            description="Test sequence 4",
            source="test",
            family_id="test_family",
        ),
    ]


@pytest.fixture
def diverse_sequences():
    """Create more diverse sequences for testing."""
    return [
        SequenceRecord(seq_id="d1", sequence="AAAAAAAA", source="test"),
        SequenceRecord(seq_id="d2", sequence="AAAAAAAB", source="test"),
        SequenceRecord(seq_id="d3", sequence="BBBBBBBB", source="test"),
        SequenceRecord(seq_id="d4", sequence="CCCCCCCC", source="test"),
        SequenceRecord(seq_id="d5", sequence="DDDDDDDD", source="test"),
    ]


@pytest.fixture
def aligned_sequences():
    """Create aligned sequences for conservation testing."""
    return [
        "MVKLTDGSTE",
        "MVKLTDGSTQ",
        "MVKLTDGSTA",
        "MVKLTDGSTV",
    ]


# --- Model Tests ---

class TestSequenceRecord:
    """Tests for SequenceRecord model."""

    def test_sequence_record_creation(self):
        """Test creating a sequence record."""
        record = SequenceRecord(
            seq_id="test",
            sequence="MVKLTDGSTE",
            description="Test",
        )
        assert record.seq_id == "test"
        assert record.sequence == "MVKLTDGSTE"
        assert record.length == 10

    def test_sequence_record_defaults(self):
        """Test default values."""
        record = SequenceRecord(seq_id="t", sequence="AAA")
        assert record.description == ""
        assert record.source == ""
        assert record.family_id == ""


class TestSequenceCluster:
    """Tests for SequenceCluster model."""

    def test_cluster_creation(self, sample_sequences):
        """Test creating a sequence cluster."""
        cluster = SequenceCluster(
            cluster_id=0,
            representative=sample_sequences[0],
            members=sample_sequences[:2],
            identity_threshold=0.8,
        )
        assert cluster.cluster_id == 0
        assert cluster.size == 2
        assert cluster.representative.seq_id == "seq1"


class TestClusteringResult:
    """Tests for ClusteringResult model."""

    def test_clustering_result(self, sample_sequences):
        """Test clustering result metrics."""
        cluster1 = SequenceCluster(
            cluster_id=0,
            representative=sample_sequences[0],
            members=sample_sequences[:2],
            identity_threshold=0.8,
        )
        cluster2 = SequenceCluster(
            cluster_id=1,
            representative=sample_sequences[2],
            members=sample_sequences[2:4],
            identity_threshold=0.8,
        )
        result = ClusteringResult(
            hallmark_id="test",
            total_sequences=4,
            clusters=[cluster1, cluster2],
            identity_threshold=0.8,
        )
        assert result.num_clusters == 2
        assert result.compression_ratio == 0.5  # 2/4

    def test_empty_clustering_result(self):
        """Test empty clustering result."""
        result = ClusteringResult(
            hallmark_id="test",
            total_sequences=0,
            clusters=[],
            identity_threshold=0.8,
        )
        assert result.num_clusters == 0
        assert result.compression_ratio == 0.0


class TestConservedRegion:
    """Tests for ConservedRegion model."""

    def test_conserved_region(self):
        """Test conserved region creation."""
        region = ConservedRegion(
            start=10,
            end=20,
            conservation_score=0.95,
            consensus="MVKLTDGSTE",
        )
        assert region.length == 10
        assert region.conservation_score == 0.95


class TestConservationAnalysis:
    """Tests for ConservationAnalysis model."""

    def test_conservation_analysis(self):
        """Test conservation analysis creation."""
        regions = [
            ConservedRegion(start=0, end=10, conservation_score=0.9, consensus="A" * 10),
            ConservedRegion(start=20, end=30, conservation_score=0.85, consensus="B" * 10),
        ]
        analysis = ConservationAnalysis(
            hallmark_id="test",
            alignment_length=50,
            position_scores=[0.9] * 50,
            conserved_regions=regions,
            overall_conservation=0.87,
        )
        assert analysis.num_conserved_regions == 2
        assert analysis.longest_conserved_region == 10


class TestFeasibilityRating:
    """Tests for FeasibilityRating enum."""

    def test_rating_values(self):
        """Test rating enum values."""
        assert FeasibilityRating.EXCELLENT.value == "excellent"
        assert FeasibilityRating.GOOD.value == "good"
        assert FeasibilityRating.MODERATE.value == "moderate"
        assert FeasibilityRating.DIFFICULT.value == "difficult"
        assert FeasibilityRating.NOT_FEASIBLE.value == "not_feasible"


class TestDiversityMetrics:
    """Tests for DiversityMetrics model."""

    def test_diversity_metrics(self):
        """Test diversity metrics creation."""
        metrics = DiversityMetrics(
            hallmark_id="test",
            total_sequences=100,
            avg_sequence_length=350.0,
            length_std=50.0,
        )
        assert metrics.total_sequences == 100
        assert metrics.clustering_70 is None
        assert metrics.clustering_80 is None


class TestFeasibilityAssessment:
    """Tests for FeasibilityAssessment model."""

    def test_feasibility_summary(self):
        """Test feasibility assessment summary."""
        metrics = DiversityMetrics(hallmark_id="test", total_sequences=100)
        assessment = FeasibilityAssessment(
            hallmark_id="test",
            rating=FeasibilityRating.GOOD,
            primer_feasible=True,
            num_primer_sets=2,
            probe_recommended=False,
            num_probes_estimated=0,
            rationale="Test rationale",
            metrics=metrics,
        )
        summary = assessment.summary()
        assert "good" in summary.lower()  # Rating in any case
        assert "test" in summary


# --- Sequence Tests ---

class TestSequenceStats:
    """Tests for sequence_stats function."""

    def test_sequence_stats(self, sample_sequences):
        """Test calculating sequence statistics."""
        stats = sequence_stats(sample_sequences)
        assert stats["count"] == 4
        assert stats["avg_length"] == 10
        assert stats["min_length"] == 10
        assert stats["max_length"] == 10
        assert stats["std_length"] == 0.0

    def test_empty_sequences(self):
        """Test stats for empty sequence list."""
        stats = sequence_stats([])
        assert stats["count"] == 0
        assert stats["avg_length"] == 0

    def test_variable_lengths(self):
        """Test stats for variable length sequences."""
        seqs = [
            SequenceRecord(seq_id="a", sequence="AAA"),
            SequenceRecord(seq_id="b", sequence="AAAAAA"),
            SequenceRecord(seq_id="c", sequence="AAAAAAAAA"),
        ]
        stats = sequence_stats(seqs)
        assert stats["count"] == 3
        assert stats["avg_length"] == 6.0
        assert stats["min_length"] == 3
        assert stats["max_length"] == 9


class TestWriteFasta:
    """Tests for write_fasta function."""

    def test_write_fasta(self, tmp_path, sample_sequences):
        """Test writing sequences to FASTA."""
        output = tmp_path / "test.fasta"
        count = write_fasta(sample_sequences, output)
        assert count == 4
        assert output.exists()

        content = output.read_text()
        assert ">seq1" in content
        assert "MVKLTDGSTE" in content

    def test_write_empty_fasta(self, tmp_path):
        """Test writing empty FASTA."""
        output = tmp_path / "empty.fasta"
        count = write_fasta([], output)
        assert count == 0
        assert output.exists()


# --- Clustering Tests ---

class TestClusterSequences:
    """Tests for cluster_sequences function."""

    def test_cluster_similar_sequences(self, sample_sequences):
        """Test clustering similar sequences."""
        result = cluster_sequences(
            sample_sequences,
            identity_threshold=0.8,
            hallmark_id="test",
        )
        # All 4 sequences are very similar (90% identity)
        # Should cluster into 1 or 2 clusters
        assert result.num_clusters <= 2
        assert result.total_sequences == 4

    def test_cluster_diverse_sequences(self, diverse_sequences):
        """Test clustering diverse sequences."""
        result = cluster_sequences(
            diverse_sequences,
            identity_threshold=0.8,
            hallmark_id="test",
        )
        # Different sequences should form multiple clusters
        assert result.num_clusters >= 2

    def test_cluster_empty(self):
        """Test clustering empty list."""
        result = cluster_sequences([], identity_threshold=0.8)
        assert result.num_clusters == 0
        assert result.total_sequences == 0

    def test_cluster_single_sequence(self):
        """Test clustering single sequence."""
        seqs = [SequenceRecord(seq_id="single", sequence="MVKLTDGSTE")]
        result = cluster_sequences(seqs, identity_threshold=0.8)
        assert result.num_clusters == 1


class TestClusterAtMultipleThresholds:
    """Tests for cluster_at_multiple_thresholds function."""

    def test_multiple_thresholds(self, sample_sequences):
        """Test clustering at multiple thresholds."""
        results = cluster_at_multiple_thresholds(
            sample_sequences,
            thresholds=[0.7, 0.8, 0.9],
            hallmark_id="test",
        )
        assert 0.7 in results
        assert 0.8 in results
        assert 0.9 in results
        # Lower threshold = fewer clusters (more permissive)
        assert results[0.7].num_clusters <= results[0.9].num_clusters


# --- Conservation Tests ---

class TestCalculatePositionConservation:
    """Tests for calculate_position_conservation function."""

    def test_perfect_conservation(self):
        """Test perfectly conserved positions."""
        aligned = ["AAAA", "AAAA", "AAAA"]
        scores = calculate_position_conservation(aligned)
        assert len(scores) == 4
        assert all(s == 1.0 for s in scores)

    def test_no_conservation(self):
        """Test no conservation."""
        aligned = ["ABCD", "EFGH", "IJKL", "MNOP"]
        scores = calculate_position_conservation(aligned)
        # Each position has different residue, max frequency = 0.25
        assert all(s <= 0.25 for s in scores)

    def test_partial_conservation(self):
        """Test partial conservation."""
        aligned = ["AAAB", "AAAC", "AAAD"]
        scores = calculate_position_conservation(aligned)
        # First 3 positions are perfectly conserved
        assert scores[0] == 1.0
        assert scores[1] == 1.0
        assert scores[2] == 1.0
        # Last position is not conserved
        assert scores[3] < 0.5

    def test_gap_handling(self):
        """Test handling of gaps."""
        aligned = ["AA-A", "AAAA", "AA-A"]
        scores = calculate_position_conservation(aligned)
        # Position with gaps should have lower score due to gap penalty
        assert scores[2] < scores[0]


class TestFindConservedRegions:
    """Tests for find_conserved_regions function."""

    def test_find_regions(self, aligned_sequences):
        """Test finding conserved regions."""
        scores = calculate_position_conservation(aligned_sequences)
        regions = find_conserved_regions(
            aligned_sequences,
            scores,
            min_length=3,
            min_score=0.7,
        )
        # Most positions are conserved except the last
        assert len(regions) >= 1

    def test_no_conserved_regions(self):
        """Test when no regions meet criteria."""
        aligned = ["ABCDEFGH", "IJKLMNOP", "QRSTUVWX"]
        scores = calculate_position_conservation(aligned)
        regions = find_conserved_regions(
            aligned,
            scores,
            min_length=3,
            min_score=0.9,
        )
        assert len(regions) == 0


class TestAnalyzeConservation:
    """Tests for analyze_conservation function."""

    def test_analyze_conservation(self, sample_sequences):
        """Test full conservation analysis."""
        analysis = analyze_conservation(sample_sequences, "test")
        assert analysis.hallmark_id == "test"
        assert analysis.alignment_length > 0
        assert 0 <= analysis.overall_conservation <= 1

    def test_analyze_empty(self):
        """Test analyzing empty sequences."""
        analysis = analyze_conservation([], "test")
        assert analysis.alignment_length == 0
        assert analysis.overall_conservation == 0.0


class TestAlignSequences:
    """Tests for align_sequences function."""

    def test_simple_alignment(self, sample_sequences):
        """Test simple alignment."""
        aligned = align_sequences(sample_sequences)
        assert len(aligned) == 4
        # All sequences same length after alignment
        lengths = [len(s) for s in aligned]
        assert len(set(lengths)) == 1


class TestConservationSummary:
    """Tests for conservation_summary function."""

    def test_summary(self):
        """Test generating conservation summary."""
        regions = [
            ConservedRegion(start=0, end=10, conservation_score=0.9, consensus="A" * 10),
        ]
        analysis = ConservationAnalysis(
            hallmark_id="test",
            alignment_length=50,
            position_scores=[0.8] * 50,
            conserved_regions=regions,
            overall_conservation=0.8,
        )
        summary = conservation_summary(analysis)
        assert summary["hallmark_id"] == "test"
        assert summary["alignment_length"] == 50
        assert summary["num_conserved_regions"] == 1
        assert summary["conserved_fraction"] == 0.2  # 10/50


# --- Feasibility Tests ---

class TestAssessFeasibility:
    """Tests for assess_feasibility function."""

    def test_excellent_rating(self, sample_sequences):
        """Test excellent feasibility rating."""
        # Create metrics with low diversity
        # Need many sequences with few clusters for low compression ratio
        # EXCELLENT requires: num_clusters <= 3 AND compression < 0.1
        # compression = num_clusters / total_sequences
        # So for 1 cluster, need 1/total < 0.1, meaning total > 10
        many_members = sample_sequences * 5  # 20 sequences
        cluster = SequenceCluster(
            cluster_id=0,
            representative=sample_sequences[0],
            members=many_members,
            identity_threshold=0.8,
        )
        clustering_80 = ClusteringResult(
            hallmark_id="test",
            total_sequences=20,
            clusters=[cluster],  # Only 1 cluster, compression = 1/20 = 0.05
            identity_threshold=0.8,
        )
        metrics = DiversityMetrics(
            hallmark_id="test",
            total_sequences=20,
            clustering_80=clustering_80,
        )
        assessment = assess_feasibility(metrics)
        # 1 cluster with low compression should give EXCELLENT rating
        assert assessment.rating == FeasibilityRating.EXCELLENT
        assert assessment.primer_feasible is True
        assert assessment.num_primer_sets == 1

    def test_no_sequences(self):
        """Test assessment with no sequences."""
        metrics = DiversityMetrics(
            hallmark_id="test",
            total_sequences=0,
        )
        assessment = assess_feasibility(metrics)
        assert assessment.rating == FeasibilityRating.NOT_FEASIBLE
        assert assessment.primer_feasible is False

    def test_difficult_rating(self, sample_sequences):
        """Test difficult feasibility rating."""
        # Create many clusters
        clusters = [
            SequenceCluster(
                cluster_id=i,
                representative=sample_sequences[0],
                members=[sample_sequences[0]],
                identity_threshold=0.8,
            )
            for i in range(50)  # 50 clusters = difficult
        ]
        clustering_80 = ClusteringResult(
            hallmark_id="test",
            total_sequences=100,
            clusters=clusters,
            identity_threshold=0.8,
        )
        metrics = DiversityMetrics(
            hallmark_id="test",
            total_sequences=100,
            clustering_80=clustering_80,
        )
        assessment = assess_feasibility(metrics)
        assert assessment.rating == FeasibilityRating.DIFFICULT
        assert assessment.primer_feasible is False
        assert assessment.probe_recommended is True


class TestDiversityReport:
    """Tests for DiversityReport model."""

    def test_report_statistics(self):
        """Test report statistics."""
        metrics1 = DiversityMetrics(hallmark_id="h1", total_sequences=100)
        metrics2 = DiversityMetrics(hallmark_id="h2", total_sequences=50)

        assessments = [
            FeasibilityAssessment(
                hallmark_id="h1",
                rating=FeasibilityRating.EXCELLENT,
                primer_feasible=True,
                num_primer_sets=1,
                probe_recommended=False,
                num_probes_estimated=0,
                rationale="Test",
                metrics=metrics1,
            ),
            FeasibilityAssessment(
                hallmark_id="h2",
                rating=FeasibilityRating.DIFFICULT,
                primer_feasible=False,
                num_primer_sets=0,
                probe_recommended=True,
                num_probes_estimated=10,
                rationale="Test",
                metrics=metrics2,
            ),
        ]
        report = DiversityReport(
            panel_name="test",
            assessments=assessments,
        )
        assert report.total_hallmarks == 2
        assert report.primer_feasible_count == 1
        assert report.probe_recommended_count == 1
        assert report.total_primers_needed == 1
        assert report.total_probes_needed == 10

    def test_by_rating(self):
        """Test grouping by rating."""
        metrics = DiversityMetrics(hallmark_id="h1", total_sequences=100)
        assessments = [
            FeasibilityAssessment(
                hallmark_id="h1",
                rating=FeasibilityRating.EXCELLENT,
                primer_feasible=True,
                num_primer_sets=1,
                probe_recommended=False,
                num_probes_estimated=0,
                rationale="Test",
                metrics=metrics,
            ),
            FeasibilityAssessment(
                hallmark_id="h2",
                rating=FeasibilityRating.EXCELLENT,
                primer_feasible=True,
                num_primer_sets=1,
                probe_recommended=False,
                num_probes_estimated=0,
                rationale="Test",
                metrics=metrics,
            ),
        ]
        report = DiversityReport(panel_name="test", assessments=assessments)
        by_rating = report.by_rating()
        assert by_rating[FeasibilityRating.EXCELLENT] == 2


class TestGenerateFeasibilitySummary:
    """Tests for generate_feasibility_summary function."""

    def test_generate_summary(self):
        """Test generating feasibility summary."""
        metrics = DiversityMetrics(hallmark_id="h1", total_sequences=100)
        assessments = [
            FeasibilityAssessment(
                hallmark_id="h1",
                rating=FeasibilityRating.GOOD,
                primer_feasible=True,
                num_primer_sets=2,
                probe_recommended=False,
                num_probes_estimated=0,
                rationale="Test",
                metrics=metrics,
            ),
        ]
        report = DiversityReport(panel_name="test", assessments=assessments)
        summary = generate_feasibility_summary(report)

        assert summary["panel_name"] == "test"
        assert summary["total_hallmarks"] == 1
        assert summary["primer_feasible"] == 1
        assert "recommendation" in summary


# --- Integration Tests ---

class TestIntegration:
    """Integration tests for diversity module."""

    def test_full_analysis_workflow(self, sample_sequences):
        """Test full analysis workflow."""
        # Step 1: Cluster sequences
        clustering = cluster_sequences(
            sample_sequences,
            identity_threshold=0.8,
            hallmark_id="test",
        )
        assert clustering.num_clusters >= 1

        # Step 2: Analyze conservation
        conservation = analyze_conservation(sample_sequences, "test")
        assert conservation.alignment_length > 0

        # Step 3: Create diversity metrics
        metrics = DiversityMetrics(
            hallmark_id="test",
            total_sequences=len(sample_sequences),
            clustering_80=clustering,
            conservation=conservation,
        )

        # Step 4: Assess feasibility
        assessment = assess_feasibility(metrics)
        assert assessment.rating is not None
        assert assessment.rationale != ""

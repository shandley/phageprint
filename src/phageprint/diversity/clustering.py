"""Sequence clustering for diversity analysis.

This module provides functions to cluster protein sequences by identity
to assess diversity within hallmark gene families.

For production use, external tools like CD-HIT or MMseqs2 are recommended
for large-scale clustering. This module provides a pure-Python implementation
suitable for smaller datasets.
"""

import subprocess
import tempfile
from pathlib import Path
from typing import Callable

from .models import ClusteringResult, SequenceCluster, SequenceRecord
from .sequences import write_fasta


def cluster_sequences(
    sequences: list[SequenceRecord],
    identity_threshold: float = 0.8,
    method: str = "greedy",
    hallmark_id: str = "",
) -> ClusteringResult:
    """Cluster sequences by identity threshold.

    Args:
        sequences: List of SequenceRecord objects
        identity_threshold: Identity threshold (0.0-1.0)
        method: Clustering method ("greedy", "cdhit", "mmseqs2")
        hallmark_id: Hallmark ID for the result

    Returns:
        ClusteringResult object
    """
    if not sequences:
        return ClusteringResult(
            hallmark_id=hallmark_id,
            total_sequences=0,
            clusters=[],
            identity_threshold=identity_threshold,
        )

    if method == "greedy":
        clusters = _greedy_cluster(sequences, identity_threshold)
    elif method == "cdhit":
        clusters = _cdhit_cluster(sequences, identity_threshold)
    elif method == "mmseqs2":
        clusters = _mmseqs2_cluster(sequences, identity_threshold)
    else:
        clusters = _greedy_cluster(sequences, identity_threshold)

    return ClusteringResult(
        hallmark_id=hallmark_id,
        total_sequences=len(sequences),
        clusters=clusters,
        identity_threshold=identity_threshold,
    )


def _greedy_cluster(
    sequences: list[SequenceRecord],
    identity_threshold: float,
) -> list[SequenceCluster]:
    """Greedy clustering algorithm.

    Assigns each sequence to the first cluster with a representative
    above the identity threshold, or creates a new cluster.

    This is O(n^2) and suitable for small datasets (<1000 sequences).

    Args:
        sequences: List of sequences to cluster
        identity_threshold: Identity threshold

    Returns:
        List of SequenceCluster objects
    """
    # Sort by length (longest first) for better representatives
    sorted_seqs = sorted(sequences, key=lambda s: s.length, reverse=True)

    clusters: list[SequenceCluster] = []

    for seq in sorted_seqs:
        assigned = False

        for cluster in clusters:
            # Check identity with representative
            identity = _sequence_identity(seq.sequence, cluster.representative.sequence)
            if identity >= identity_threshold:
                cluster.members.append(seq)
                assigned = True
                break

        if not assigned:
            # Create new cluster with this sequence as representative
            new_cluster = SequenceCluster(
                cluster_id=len(clusters),
                representative=seq,
                members=[seq],
                identity_threshold=identity_threshold,
            )
            clusters.append(new_cluster)

    return clusters


def _sequence_identity(seq1: str, seq2: str) -> float:
    """Calculate sequence identity between two sequences.

    Uses a simple alignment-free k-mer based estimate for speed.
    For accurate identity, use proper alignment tools.

    Args:
        seq1: First sequence
        seq2: Second sequence

    Returns:
        Identity estimate (0.0-1.0)
    """
    # Use k-mer based identity estimate (faster than alignment)
    k = 3  # k-mer size
    if len(seq1) < k or len(seq2) < k:
        # For very short sequences, use exact matching
        shorter = seq1 if len(seq1) <= len(seq2) else seq2
        longer = seq2 if len(seq1) <= len(seq2) else seq1
        if shorter in longer:
            return len(shorter) / len(longer)
        return 0.0

    # Get k-mers for each sequence
    kmers1 = set(seq1[i:i+k] for i in range(len(seq1) - k + 1))
    kmers2 = set(seq2[i:i+k] for i in range(len(seq2) - k + 1))

    # Jaccard similarity of k-mers
    intersection = len(kmers1 & kmers2)
    union = len(kmers1 | kmers2)

    if union == 0:
        return 0.0

    jaccard = intersection / union

    # Convert Jaccard to approximate identity
    # This is a rough approximation; real identity requires alignment
    # Jaccard of 0.5 roughly corresponds to ~70% identity for proteins
    # Jaccard of 0.7 roughly corresponds to ~85% identity
    # Jaccard of 0.9 roughly corresponds to ~95% identity
    identity = jaccard ** 0.5  # Square root gives better approximation

    return min(identity, 1.0)


def _cdhit_cluster(
    sequences: list[SequenceRecord],
    identity_threshold: float,
) -> list[SequenceCluster]:
    """Cluster using CD-HIT (if installed).

    CD-HIT is much faster and more accurate for large datasets.

    Args:
        sequences: List of sequences to cluster
        identity_threshold: Identity threshold

    Returns:
        List of SequenceCluster objects
    """
    # Check if CD-HIT is available
    try:
        subprocess.run(["cd-hit", "-h"], capture_output=True, check=False)
    except FileNotFoundError:
        # Fall back to greedy if CD-HIT not installed
        return _greedy_cluster(sequences, identity_threshold)

    with tempfile.TemporaryDirectory() as tmpdir:
        input_fasta = Path(tmpdir) / "input.fasta"
        output_fasta = Path(tmpdir) / "output.fasta"
        cluster_file = Path(tmpdir) / "output.fasta.clstr"

        # Write input FASTA
        write_fasta(sequences, input_fasta)

        # Run CD-HIT
        cmd = [
            "cd-hit",
            "-i", str(input_fasta),
            "-o", str(output_fasta),
            "-c", str(identity_threshold),
            "-n", "5" if identity_threshold >= 0.7 else "4",
            "-d", "0",
            "-M", "0",  # Unlimited memory
            "-T", "1",  # Single thread
        ]

        result = subprocess.run(cmd, capture_output=True, text=True)
        if result.returncode != 0:
            return _greedy_cluster(sequences, identity_threshold)

        # Parse cluster file
        return _parse_cdhit_clusters(cluster_file, sequences, identity_threshold)


def _parse_cdhit_clusters(
    cluster_file: Path,
    sequences: list[SequenceRecord],
    identity_threshold: float,
) -> list[SequenceCluster]:
    """Parse CD-HIT cluster file.

    Args:
        cluster_file: Path to .clstr file
        sequences: Original sequences
        identity_threshold: Identity threshold

    Returns:
        List of SequenceCluster objects
    """
    # Build sequence lookup
    seq_lookup = {seq.seq_id: seq for seq in sequences}

    clusters: list[SequenceCluster] = []
    current_cluster: list[str] = []
    representative: str | None = None

    with open(cluster_file) as f:
        for line in f:
            line = line.strip()
            if line.startswith(">Cluster"):
                # Save previous cluster
                if current_cluster and representative:
                    cluster = SequenceCluster(
                        cluster_id=len(clusters),
                        representative=seq_lookup.get(representative, sequences[0]),
                        members=[seq_lookup[sid] for sid in current_cluster if sid in seq_lookup],
                        identity_threshold=identity_threshold,
                    )
                    clusters.append(cluster)
                current_cluster = []
                representative = None
            else:
                # Parse member line
                # Format: 0\t123aa, >seq_id... *
                parts = line.split(">")
                if len(parts) > 1:
                    seq_id = parts[1].split("...")[0].strip()
                    current_cluster.append(seq_id)
                    if line.endswith("*"):
                        representative = seq_id

    # Save last cluster
    if current_cluster and representative:
        cluster = SequenceCluster(
            cluster_id=len(clusters),
            representative=seq_lookup.get(representative, sequences[0]),
            members=[seq_lookup[sid] for sid in current_cluster if sid in seq_lookup],
            identity_threshold=identity_threshold,
        )
        clusters.append(cluster)

    return clusters


def _mmseqs2_cluster(
    sequences: list[SequenceRecord],
    identity_threshold: float,
) -> list[SequenceCluster]:
    """Cluster using MMseqs2 (if installed).

    MMseqs2 is very fast and scales well to large datasets.

    Args:
        sequences: List of sequences to cluster
        identity_threshold: Identity threshold

    Returns:
        List of SequenceCluster objects
    """
    # Check if MMseqs2 is available
    try:
        subprocess.run(["mmseqs", "-h"], capture_output=True, check=False)
    except FileNotFoundError:
        return _greedy_cluster(sequences, identity_threshold)

    with tempfile.TemporaryDirectory() as tmpdir:
        tmpdir_path = Path(tmpdir)
        input_fasta = tmpdir_path / "input.fasta"
        db_path = tmpdir_path / "db"
        cluster_path = tmpdir_path / "cluster"
        result_path = tmpdir_path / "result.tsv"

        # Write input FASTA
        write_fasta(sequences, input_fasta)

        # Create database
        subprocess.run(
            ["mmseqs", "createdb", str(input_fasta), str(db_path)],
            capture_output=True,
            check=True,
        )

        # Cluster
        subprocess.run(
            [
                "mmseqs", "cluster",
                str(db_path), str(cluster_path), str(tmpdir_path),
                "--min-seq-id", str(identity_threshold),
                "-c", "0.8",  # Coverage
                "--cov-mode", "0",
            ],
            capture_output=True,
            check=True,
        )

        # Convert to TSV
        subprocess.run(
            [
                "mmseqs", "createtsv",
                str(db_path), str(db_path), str(cluster_path), str(result_path),
            ],
            capture_output=True,
            check=True,
        )

        # Parse result
        return _parse_mmseqs2_clusters(result_path, sequences, identity_threshold)


def _parse_mmseqs2_clusters(
    result_file: Path,
    sequences: list[SequenceRecord],
    identity_threshold: float,
) -> list[SequenceCluster]:
    """Parse MMseqs2 cluster TSV.

    Args:
        result_file: Path to result TSV
        sequences: Original sequences
        identity_threshold: Identity threshold

    Returns:
        List of SequenceCluster objects
    """
    seq_lookup = {seq.seq_id: seq for seq in sequences}

    # TSV format: representative_id\tmember_id
    cluster_members: dict[str, list[str]] = {}

    with open(result_file) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 2:
                rep_id, member_id = parts[0], parts[1]
                if rep_id not in cluster_members:
                    cluster_members[rep_id] = []
                cluster_members[rep_id].append(member_id)

    clusters: list[SequenceCluster] = []
    for i, (rep_id, members) in enumerate(cluster_members.items()):
        if rep_id in seq_lookup:
            cluster = SequenceCluster(
                cluster_id=i,
                representative=seq_lookup[rep_id],
                members=[seq_lookup[mid] for mid in members if mid in seq_lookup],
                identity_threshold=identity_threshold,
            )
            clusters.append(cluster)

    return clusters


def cluster_at_multiple_thresholds(
    sequences: list[SequenceRecord],
    thresholds: list[float] = [0.7, 0.8, 0.9],
    hallmark_id: str = "",
    method: str = "greedy",
) -> dict[float, ClusteringResult]:
    """Cluster sequences at multiple identity thresholds.

    Args:
        sequences: List of SequenceRecord objects
        thresholds: List of identity thresholds
        hallmark_id: Hallmark ID for results
        method: Clustering method

    Returns:
        Dictionary mapping threshold to ClusteringResult
    """
    results = {}
    for threshold in thresholds:
        results[threshold] = cluster_sequences(
            sequences,
            identity_threshold=threshold,
            method=method,
            hallmark_id=hallmark_id,
        )
    return results

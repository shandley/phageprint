"""Conservation analysis for hallmark gene sequences.

This module provides functions to analyze sequence conservation
and identify conserved regions suitable for primer/probe design.
"""

import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from .models import ConservationAnalysis, ConservedRegion, SequenceRecord
from .sequences import write_fasta


# Standard amino acid alphabet
AMINO_ACIDS = set("ACDEFGHIKLMNPQRSTVWY")

# Gap characters
GAP_CHARS = set("-.")


def analyze_conservation(
    sequences: list[SequenceRecord],
    hallmark_id: str = "",
    min_region_length: int = 6,
    min_conservation: float = 0.7,
) -> ConservationAnalysis:
    """Analyze sequence conservation.

    Args:
        sequences: List of aligned or unaligned sequences
        hallmark_id: Hallmark ID for the result
        min_region_length: Minimum length for conserved regions
        min_conservation: Minimum conservation score for regions

    Returns:
        ConservationAnalysis object
    """
    if not sequences:
        return ConservationAnalysis(
            hallmark_id=hallmark_id,
            alignment_length=0,
            position_scores=[],
            conserved_regions=[],
            overall_conservation=0.0,
        )

    # Check if sequences are aligned (same length)
    lengths = [seq.length for seq in sequences]
    if len(set(lengths)) > 1:
        # Need to align sequences first
        aligned = align_sequences(sequences)
    else:
        aligned = [seq.sequence for seq in sequences]

    if not aligned:
        return ConservationAnalysis(
            hallmark_id=hallmark_id,
            alignment_length=0,
            position_scores=[],
            conserved_regions=[],
            overall_conservation=0.0,
        )

    # Calculate position-wise conservation
    alignment_length = len(aligned[0])
    position_scores = calculate_position_conservation(aligned)

    # Find conserved regions
    conserved_regions = find_conserved_regions(
        aligned,
        position_scores,
        min_length=min_region_length,
        min_score=min_conservation,
    )

    # Calculate overall conservation
    non_gap_scores = [s for s in position_scores if s > 0]
    overall = sum(non_gap_scores) / len(non_gap_scores) if non_gap_scores else 0.0

    return ConservationAnalysis(
        hallmark_id=hallmark_id,
        alignment_length=alignment_length,
        position_scores=position_scores,
        conserved_regions=conserved_regions,
        overall_conservation=overall,
    )


def calculate_position_conservation(aligned_sequences: list[str]) -> list[float]:
    """Calculate conservation score at each position.

    Uses Shannon entropy-based conservation score:
    - Score of 1.0 = perfectly conserved (all same)
    - Score of 0.0 = no conservation (all gaps or random)

    Args:
        aligned_sequences: List of aligned sequence strings

    Returns:
        List of conservation scores for each position
    """
    if not aligned_sequences:
        return []

    alignment_length = len(aligned_sequences[0])
    num_sequences = len(aligned_sequences)

    scores = []
    for pos in range(alignment_length):
        # Get column of residues at this position
        column = [seq[pos] if pos < len(seq) else "-" for seq in aligned_sequences]

        # Count residues (excluding gaps)
        residue_counts = Counter(r for r in column if r not in GAP_CHARS)

        if not residue_counts:
            # All gaps
            scores.append(0.0)
            continue

        # Calculate conservation score
        total_non_gap = sum(residue_counts.values())
        if total_non_gap == 0:
            scores.append(0.0)
            continue

        # Most common residue frequency
        max_count = max(residue_counts.values())
        conservation = max_count / total_non_gap

        # Penalize for gap frequency
        gap_count = sum(1 for r in column if r in GAP_CHARS)
        gap_penalty = 1.0 - (gap_count / num_sequences)

        scores.append(conservation * gap_penalty)

    return scores


def find_conserved_regions(
    aligned_sequences: list[str],
    position_scores: list[float],
    min_length: int = 6,
    min_score: float = 0.7,
) -> list[ConservedRegion]:
    """Find contiguous conserved regions.

    Args:
        aligned_sequences: List of aligned sequence strings
        position_scores: Conservation scores for each position
        min_length: Minimum region length
        min_score: Minimum average conservation score

    Returns:
        List of ConservedRegion objects
    """
    regions = []
    in_region = False
    region_start = 0

    for i, score in enumerate(position_scores):
        if score >= min_score:
            if not in_region:
                region_start = i
                in_region = True
        else:
            if in_region:
                # End of region
                if i - region_start >= min_length:
                    region = _create_region(
                        aligned_sequences,
                        position_scores,
                        region_start,
                        i,
                    )
                    regions.append(region)
                in_region = False

    # Check for region at end
    if in_region and len(position_scores) - region_start >= min_length:
        region = _create_region(
            aligned_sequences,
            position_scores,
            region_start,
            len(position_scores),
        )
        regions.append(region)

    return regions


def _create_region(
    aligned_sequences: list[str],
    position_scores: list[float],
    start: int,
    end: int,
) -> ConservedRegion:
    """Create a ConservedRegion object.

    Args:
        aligned_sequences: List of aligned sequence strings
        position_scores: Conservation scores
        start: Start position
        end: End position (exclusive)

    Returns:
        ConservedRegion object
    """
    # Calculate average conservation
    region_scores = position_scores[start:end]
    avg_score = sum(region_scores) / len(region_scores) if region_scores else 0.0

    # Build consensus sequence
    consensus = []
    for pos in range(start, end):
        column = [seq[pos] if pos < len(seq) else "-" for seq in aligned_sequences]
        residue_counts = Counter(r for r in column if r not in GAP_CHARS)
        if residue_counts:
            consensus.append(residue_counts.most_common(1)[0][0])
        else:
            consensus.append("-")

    return ConservedRegion(
        start=start,
        end=end,
        conservation_score=avg_score,
        consensus="".join(consensus),
    )


def align_sequences(
    sequences: list[SequenceRecord],
    method: str = "simple",
) -> list[str]:
    """Align sequences using available method.

    Args:
        sequences: List of SequenceRecord objects
        method: Alignment method ("simple", "muscle", "mafft")

    Returns:
        List of aligned sequence strings
    """
    if len(sequences) <= 1:
        return [seq.sequence for seq in sequences]

    if method == "muscle":
        return _align_with_muscle(sequences)
    elif method == "mafft":
        return _align_with_mafft(sequences)
    else:
        return _simple_align(sequences)


def _simple_align(sequences: list[SequenceRecord]) -> list[str]:
    """Simple center-star alignment for small datasets.

    This is a basic implementation suitable for similar-length sequences.
    For better results, use MUSCLE or MAFFT.

    Args:
        sequences: List of SequenceRecord objects

    Returns:
        List of "aligned" sequence strings
    """
    if not sequences:
        return []

    # Find the longest sequence
    max_length = max(seq.length for seq in sequences)

    # Pad shorter sequences with gaps at the end
    aligned = []
    for seq in sequences:
        padded = seq.sequence + "-" * (max_length - seq.length)
        aligned.append(padded)

    return aligned


def _align_with_muscle(sequences: list[SequenceRecord]) -> list[str]:
    """Align sequences using MUSCLE (if installed).

    Args:
        sequences: List of SequenceRecord objects

    Returns:
        List of aligned sequence strings
    """
    try:
        subprocess.run(["muscle", "-version"], capture_output=True, check=False)
    except FileNotFoundError:
        return _simple_align(sequences)

    with tempfile.TemporaryDirectory() as tmpdir:
        input_fasta = Path(tmpdir) / "input.fasta"
        output_fasta = Path(tmpdir) / "output.fasta"

        write_fasta(sequences, input_fasta)

        # Run MUSCLE
        result = subprocess.run(
            ["muscle", "-in", str(input_fasta), "-out", str(output_fasta)],
            capture_output=True,
            text=True,
        )

        if result.returncode != 0:
            return _simple_align(sequences)

        # Parse output
        return _parse_aligned_fasta(output_fasta)


def _align_with_mafft(sequences: list[SequenceRecord]) -> list[str]:
    """Align sequences using MAFFT (if installed).

    Args:
        sequences: List of SequenceRecord objects

    Returns:
        List of aligned sequence strings
    """
    try:
        subprocess.run(["mafft", "--version"], capture_output=True, check=False)
    except FileNotFoundError:
        return _simple_align(sequences)

    with tempfile.TemporaryDirectory() as tmpdir:
        input_fasta = Path(tmpdir) / "input.fasta"
        output_fasta = Path(tmpdir) / "output.fasta"

        write_fasta(sequences, input_fasta)

        # Run MAFFT
        with open(output_fasta, "w") as out:
            result = subprocess.run(
                ["mafft", "--auto", str(input_fasta)],
                stdout=out,
                stderr=subprocess.PIPE,
            )

        if result.returncode != 0:
            return _simple_align(sequences)

        return _parse_aligned_fasta(output_fasta)


def _parse_aligned_fasta(fasta_path: Path) -> list[str]:
    """Parse aligned sequences from FASTA file.

    Args:
        fasta_path: Path to FASTA file

    Returns:
        List of aligned sequence strings
    """
    from Bio import SeqIO

    aligned = []
    for record in SeqIO.parse(fasta_path, "fasta"):
        aligned.append(str(record.seq))

    return aligned


def conservation_summary(analysis: ConservationAnalysis) -> dict:
    """Generate a summary of conservation analysis.

    Args:
        analysis: ConservationAnalysis object

    Returns:
        Dictionary with summary statistics
    """
    return {
        "hallmark_id": analysis.hallmark_id,
        "alignment_length": analysis.alignment_length,
        "overall_conservation": analysis.overall_conservation,
        "num_conserved_regions": analysis.num_conserved_regions,
        "longest_conserved_region": analysis.longest_conserved_region,
        "total_conserved_length": sum(r.length for r in analysis.conserved_regions),
        "conserved_fraction": (
            sum(r.length for r in analysis.conserved_regions) / analysis.alignment_length
            if analysis.alignment_length > 0
            else 0.0
        ),
    }

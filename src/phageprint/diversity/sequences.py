"""Sequence fetching and management for diversity analysis.

This module provides functions to fetch protein sequences from PHROGs
and pVOGs databases for diversity analysis.
"""

import re
from pathlib import Path
from typing import Iterator

from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from phageprint.databases import (
    DEFAULT_DATA_DIR,
    get_backend,
    is_database_available,
)
from phageprint.databases.config import PHROGS_CONFIG
from phageprint.hallmarks import (
    HallmarkGene,
    get_hallmark,
    map_hallmark_to_database,
)

from .models import SequenceRecord


def get_phrogs_fasta_path(data_dir: Path | None = None) -> Path:
    """Get the path to the PHROGs representative sequences FASTA.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Path to the FASTA file
    """
    base_dir = data_dir or DEFAULT_DATA_DIR
    return base_dir / "phrogs" / PHROGS_CONFIG["fasta_file"]


def is_sequences_available(database: str = "phrogs", data_dir: Path | None = None) -> bool:
    """Check if sequence files are available for a database.

    Args:
        database: Database name
        data_dir: Optional custom data directory

    Returns:
        True if sequence files exist
    """
    if database == "phrogs":
        fasta_path = get_phrogs_fasta_path(data_dir)
        # Check for both tar.gz and extracted fasta
        if fasta_path.exists():
            return True
        # Check for extracted directory
        fasta_dir = fasta_path.parent / "FAA_phrog"
        return fasta_dir.exists()
    return False


def fetch_sequences_needed(data_dir: Path | None = None) -> bool:
    """Check if sequence files need to be fetched.

    Args:
        data_dir: Optional custom data directory

    Returns:
        True if sequences need to be downloaded
    """
    return not is_sequences_available("phrogs", data_dir)


def load_phrogs_sequences(
    data_dir: Path | None = None,
) -> dict[str, list[SequenceRecord]]:
    """Load all PHROGs sequences indexed by PHROG ID.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Dictionary mapping PHROG ID (e.g., "phrog_1") to list of sequences
    """
    sequences: dict[str, list[SequenceRecord]] = {}

    fasta_path = get_phrogs_fasta_path(data_dir)

    # Try the main FASTA file first
    if fasta_path.exists() and fasta_path.suffix in [".fasta", ".fa", ".faa"]:
        sequences = _load_fasta_file(fasta_path, "phrogs")
    else:
        # Check for extracted FAA directory (individual FASTA per PHROG)
        faa_dir = fasta_path.parent / "FAA_phrog"
        if faa_dir.exists():
            sequences = _load_fasta_directory(faa_dir, "phrogs")

    return sequences


def _load_fasta_file(
    fasta_path: Path,
    source: str,
) -> dict[str, list[SequenceRecord]]:
    """Load sequences from a single FASTA file.

    PHROGs representative FASTA has headers like:
    >phrog_1_representative ...
    or
    >YP_001234.1 phrog_1 ...

    Args:
        fasta_path: Path to FASTA file
        source: Source database name

    Returns:
        Dictionary mapping family ID to sequences
    """
    sequences: dict[str, list[SequenceRecord]] = {}

    try:
        for record in SeqIO.parse(fasta_path, "fasta"):
            # Extract PHROG ID from header
            family_id = _extract_phrog_id(record.id, record.description)
            if not family_id:
                continue

            seq_record = SequenceRecord(
                seq_id=record.id,
                sequence=str(record.seq),
                description=record.description,
                source=source,
                family_id=family_id,
            )

            if family_id not in sequences:
                sequences[family_id] = []
            sequences[family_id].append(seq_record)

    except Exception:
        pass

    return sequences


def _load_fasta_directory(
    fasta_dir: Path,
    source: str,
) -> dict[str, list[SequenceRecord]]:
    """Load sequences from a directory of FASTA files.

    Each file is named like "phrog_1.faa" containing sequences for that PHROG.

    Args:
        fasta_dir: Directory containing FASTA files
        source: Source database name

    Returns:
        Dictionary mapping family ID to sequences
    """
    sequences: dict[str, list[SequenceRecord]] = {}

    for fasta_file in fasta_dir.glob("*.fa*"):
        # Extract PHROG ID from filename
        match = re.match(r"phrog_(\d+)", fasta_file.stem)
        if not match:
            continue

        family_id = f"phrog_{match.group(1)}"

        try:
            for record in SeqIO.parse(fasta_file, "fasta"):
                seq_record = SequenceRecord(
                    seq_id=record.id,
                    sequence=str(record.seq),
                    description=record.description,
                    source=source,
                    family_id=family_id,
                )

                if family_id not in sequences:
                    sequences[family_id] = []
                sequences[family_id].append(seq_record)

        except Exception:
            continue

    return sequences


def _extract_phrog_id(seq_id: str, description: str) -> str | None:
    """Extract PHROG ID from sequence header.

    Args:
        seq_id: Sequence ID
        description: Full description line

    Returns:
        PHROG ID (e.g., "phrog_1") or None
    """
    # Try pattern: phrog_123 anywhere in the string
    combined = f"{seq_id} {description}"
    match = re.search(r"phrog_(\d+)", combined, re.IGNORECASE)
    if match:
        return f"phrog_{match.group(1)}"

    # Try pattern: phrog 123 or PHROG 123
    match = re.search(r"phrog\s+(\d+)", combined, re.IGNORECASE)
    if match:
        return f"phrog_{match.group(1)}"

    return None


def get_sequences_for_hallmark(
    hallmark: HallmarkGene | str,
    data_dir: Path | None = None,
    max_sequences: int = 1000,
) -> list[SequenceRecord]:
    """Get all sequences for a hallmark gene.

    Args:
        hallmark: HallmarkGene object or hallmark ID string
        data_dir: Optional custom data directory
        max_sequences: Maximum sequences to return

    Returns:
        List of SequenceRecord objects
    """
    if isinstance(hallmark, str):
        hallmark_obj = get_hallmark(hallmark)
        if hallmark_obj is None:
            return []
        hallmark = hallmark_obj

    sequences: list[SequenceRecord] = []

    # Get mapped PHROGs
    mapped_phrogs = map_hallmark_to_database(hallmark, "phrogs", data_dir=data_dir)

    if mapped_phrogs and is_sequences_available("phrogs", data_dir):
        # Load all PHROGs sequences
        all_seqs = load_phrogs_sequences(data_dir)

        for family in mapped_phrogs:
            if family.family_id in all_seqs:
                sequences.extend(all_seqs[family.family_id])

            if len(sequences) >= max_sequences:
                break

    return sequences[:max_sequences]


def get_sequences_for_family(
    family_id: str,
    database: str = "phrogs",
    data_dir: Path | None = None,
) -> list[SequenceRecord]:
    """Get sequences for a specific protein family.

    Args:
        family_id: Protein family ID (e.g., "phrog_1")
        database: Database name
        data_dir: Optional custom data directory

    Returns:
        List of SequenceRecord objects
    """
    if database == "phrogs":
        all_seqs = load_phrogs_sequences(data_dir)
        return all_seqs.get(family_id, [])

    return []


def write_fasta(
    sequences: list[SequenceRecord],
    output_path: Path,
) -> int:
    """Write sequences to a FASTA file.

    Args:
        sequences: List of SequenceRecord objects
        output_path: Output file path

    Returns:
        Number of sequences written
    """
    with open(output_path, "w") as f:
        for seq in sequences:
            f.write(f">{seq.seq_id} {seq.description}\n")
            # Write sequence in 80-character lines
            for i in range(0, len(seq.sequence), 80):
                f.write(seq.sequence[i:i+80] + "\n")

    return len(sequences)


def sequence_stats(sequences: list[SequenceRecord]) -> dict:
    """Calculate statistics for a set of sequences.

    Args:
        sequences: List of SequenceRecord objects

    Returns:
        Dictionary with statistics
    """
    if not sequences:
        return {
            "count": 0,
            "avg_length": 0,
            "min_length": 0,
            "max_length": 0,
            "std_length": 0,
        }

    lengths = [seq.length for seq in sequences]
    avg_length = sum(lengths) / len(lengths)

    # Calculate standard deviation
    variance = sum((l - avg_length) ** 2 for l in lengths) / len(lengths)
    std_length = variance ** 0.5

    return {
        "count": len(sequences),
        "avg_length": avg_length,
        "min_length": min(lengths),
        "max_length": max(lengths),
        "std_length": std_length,
    }

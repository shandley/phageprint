"""Nucleotide sequence fetching for probe design.

This module fetches nucleotide CDS sequences from GenBank
based on PHROGs sequence headers for proper probe design.
"""

import re
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

from Bio import Entrez, SeqIO
from Bio.Seq import Seq

from phageprint.diversity.models import SequenceRecord


@dataclass
class NucleotideSequence:
    """A nucleotide CDS sequence for probe design.

    Attributes:
        seq_id: Unique identifier
        nucleotide_seq: Nucleotide sequence string
        protein_seq: Original protein sequence
        accession: GenBank accession
        protein_id: Protein ID (e.g., YP_224236.1)
        coordinates: Genomic coordinates (start, end, strand)
        description: Sequence description
        hallmark_id: Source hallmark gene
        cluster_id: Source cluster ID
    """

    seq_id: str
    nucleotide_seq: str
    protein_seq: str
    accession: str
    protein_id: str = ""
    coordinates: tuple[int, int, str] = (0, 0, "+")
    description: str = ""
    hallmark_id: str = ""
    cluster_id: int = 0

    @property
    def length(self) -> int:
        """Nucleotide sequence length."""
        return len(self.nucleotide_seq)

    @property
    def gc_content(self) -> float:
        """Calculate GC content."""
        if not self.nucleotide_seq:
            return 0.0
        seq = self.nucleotide_seq.upper()
        gc = sum(1 for c in seq if c in "GC")
        return gc / len(seq) if seq else 0.0


def parse_phrogs_header(header: str) -> dict:
    """Parse PHROGs FASTA header to extract GenBank info.

    PHROGs header format:
    >phrog_2 ## NC_006953_p8 !! GeneID:3345721 !! LPPPVgp08 !! putative terminase !! YP_224236.1 !! ... !! [3009:4236](+)

    Args:
        header: PHROGs FASTA header line

    Returns:
        Dictionary with parsed fields
    """
    result = {
        "phrog_id": "",
        "accession": "",
        "gene_id": "",
        "locus_tag": "",
        "product": "",
        "protein_id": "",
        "start": 0,
        "end": 0,
        "strand": "+",
    }

    # Split by ## and !! delimiters
    parts = re.split(r"\s*##\s*|\s*!!\s*", header)

    if len(parts) >= 1:
        # First part: phrog_id
        result["phrog_id"] = parts[0].lstrip(">").strip()

    if len(parts) >= 2:
        # Second part: accession_genenum (e.g., NC_006953_p8)
        acc_match = re.match(r"([A-Z]{1,2}_?\d+)", parts[1])
        if acc_match:
            result["accession"] = acc_match.group(1)

    # Look for specific fields in remaining parts
    for part in parts[2:]:
        part = part.strip()

        # GeneID
        if part.startswith("GeneID:"):
            result["gene_id"] = part.replace("GeneID:", "").strip()

        # Protein ID (e.g., YP_224236.1)
        elif re.match(r"[A-Z]{2,3}_?\d+\.\d+", part):
            result["protein_id"] = part

        # Coordinates [start:end](strand)
        elif part.startswith("["):
            coord_match = re.match(r"\[(\d+):(\d+)\]\(([+-])\)", part)
            if coord_match:
                result["start"] = int(coord_match.group(1))
                result["end"] = int(coord_match.group(2))
                result["strand"] = coord_match.group(3)

        # Locus tag (usually short alphanumeric)
        elif re.match(r"^[A-Za-z0-9_]+gp\d+$", part) or re.match(r"^[A-Za-z0-9_]+_\d+$", part):
            result["locus_tag"] = part

    return result


def fetch_nucleotide_for_protein(
    accession: str,
    start: int,
    end: int,
    strand: str = "+",
    email: str = "phageprint@example.com",
    retries: int = 3,
) -> str | None:
    """Fetch nucleotide sequence from GenBank for a protein CDS.

    Args:
        accession: GenBank accession (e.g., NC_006953)
        start: CDS start position (0-based)
        end: CDS end position
        strand: Strand (+ or -)
        email: Email for NCBI Entrez
        retries: Number of retry attempts

    Returns:
        Nucleotide sequence string or None if failed
    """
    Entrez.email = email

    for attempt in range(retries):
        try:
            # Fetch the genome region
            handle = Entrez.efetch(
                db="nuccore",
                id=accession,
                rettype="fasta",
                retmode="text",
                seq_start=start + 1,  # Entrez uses 1-based
                seq_stop=end,
            )
            record = SeqIO.read(handle, "fasta")
            handle.close()

            seq = str(record.seq)

            # Reverse complement if on minus strand
            if strand == "-":
                seq = str(Seq(seq).reverse_complement())

            return seq

        except Exception as e:
            if attempt < retries - 1:
                time.sleep(2 ** attempt)  # Exponential backoff
            else:
                return None

    return None


def fetch_nucleotides_batch(
    proteins: list[dict],
    email: str = "phageprint@example.com",
    delay: float = 0.34,  # NCBI rate limit: 3 requests/second
) -> list[NucleotideSequence]:
    """Fetch nucleotide sequences for multiple proteins.

    Args:
        proteins: List of dicts with accession, start, end, strand
        email: Email for NCBI Entrez
        delay: Delay between requests (seconds)

    Returns:
        List of NucleotideSequence objects
    """
    Entrez.email = email
    results = []

    for i, prot in enumerate(proteins):
        if i > 0:
            time.sleep(delay)

        nuc_seq = fetch_nucleotide_for_protein(
            accession=prot["accession"],
            start=prot["start"],
            end=prot["end"],
            strand=prot.get("strand", "+"),
            email=email,
        )

        if nuc_seq:
            results.append(NucleotideSequence(
                seq_id=prot.get("seq_id", f"{prot['accession']}_{prot['start']}"),
                nucleotide_seq=nuc_seq,
                protein_seq=prot.get("protein_seq", ""),
                accession=prot["accession"],
                protein_id=prot.get("protein_id", ""),
                coordinates=(prot["start"], prot["end"], prot.get("strand", "+")),
                description=prot.get("description", ""),
                hallmark_id=prot.get("hallmark_id", ""),
                cluster_id=prot.get("cluster_id", 0),
            ))

    return results


def parse_representatives_for_nucleotides(
    representatives: list[SequenceRecord],
    hallmark_id: str = "",
) -> list[dict]:
    """Parse cluster representatives to prepare for nucleotide fetching.

    Args:
        representatives: List of SequenceRecord cluster representatives
        hallmark_id: Hallmark gene ID

    Returns:
        List of dicts ready for fetch_nucleotides_batch
    """
    proteins = []

    for i, rep in enumerate(representatives):
        # Parse the header
        parsed = parse_phrogs_header(f">{rep.seq_id} {rep.description}")

        if parsed["accession"] and parsed["start"] and parsed["end"]:
            proteins.append({
                "seq_id": f"{hallmark_id}_c{i}" if hallmark_id else rep.seq_id,
                "accession": parsed["accession"],
                "start": parsed["start"],
                "end": parsed["end"],
                "strand": parsed["strand"],
                "protein_id": parsed["protein_id"],
                "protein_seq": rep.sequence,
                "description": rep.description,
                "hallmark_id": hallmark_id,
                "cluster_id": i,
            })

    return proteins


def reverse_translate_degenerate(
    protein_seq: str,
    codon_table: str = "standard",
) -> str:
    """Reverse translate protein to degenerate nucleotide sequence.

    Uses IUPAC ambiguity codes for degenerate positions.
    This is a fallback when GenBank sequences aren't available.

    Args:
        protein_seq: Amino acid sequence
        codon_table: Codon table to use

    Returns:
        Degenerate nucleotide sequence
    """
    # Standard genetic code with degeneracy
    # Using most common codons with IUPAC ambiguity codes
    DEGENERATE_CODONS = {
        "A": "GCN",  # GCU, GCC, GCA, GCG
        "R": "MGN",  # CGU, CGC, CGA, CGG, AGA, AGG (complex)
        "N": "AAY",  # AAU, AAC
        "D": "GAY",  # GAU, GAC
        "C": "TGY",  # TGU, TGC
        "Q": "CAR",  # CAA, CAG
        "E": "GAR",  # GAA, GAG
        "G": "GGN",  # GGU, GGC, GGA, GGG
        "H": "CAY",  # CAU, CAC
        "I": "ATH",  # ATU, ATC, ATA
        "L": "YTN",  # UUA, UUG, CUU, CUC, CUA, CUG (complex)
        "K": "AAR",  # AAA, AAG
        "M": "ATG",  # AUG (no degeneracy)
        "F": "TTY",  # UUU, UUC
        "P": "CCN",  # CCU, CCC, CCA, CCG
        "S": "WSN",  # UCU, UCC, UCA, UCG, AGU, AGC (complex)
        "T": "ACN",  # ACU, ACC, ACA, ACG
        "W": "TGG",  # UGG (no degeneracy)
        "Y": "TAY",  # UAU, UAC
        "V": "GTN",  # GUU, GUC, GUA, GUG
        "*": "TRR",  # UAA, UAG, UGA (stops)
        "X": "NNN",  # Unknown
    }

    nucleotides = []
    for aa in protein_seq.upper():
        codon = DEGENERATE_CODONS.get(aa, "NNN")
        nucleotides.append(codon)

    return "".join(nucleotides)


def get_nucleotides_for_hallmark(
    hallmark_id: str,
    cluster_representatives: list[SequenceRecord],
    use_genbank: bool = True,
    fallback_to_degenerate: bool = True,
    email: str = "phageprint@example.com",
    max_fetch: int = 100,
) -> list[NucleotideSequence]:
    """Get nucleotide sequences for hallmark gene cluster representatives.

    Args:
        hallmark_id: Hallmark gene ID
        cluster_representatives: List of cluster representative sequences
        use_genbank: Try to fetch from GenBank first
        fallback_to_degenerate: Use reverse translation if GenBank fails
        email: Email for NCBI Entrez
        max_fetch: Maximum sequences to fetch from GenBank

    Returns:
        List of NucleotideSequence objects
    """
    results = []

    if use_genbank:
        # Parse headers and prepare for fetching
        proteins = parse_representatives_for_nucleotides(
            cluster_representatives[:max_fetch],
            hallmark_id,
        )

        # Fetch from GenBank
        if proteins:
            results = fetch_nucleotides_batch(proteins, email=email)

    # For any that failed or weren't fetched, use degenerate reverse translation
    if fallback_to_degenerate:
        fetched_ids = {r.cluster_id for r in results}

        for i, rep in enumerate(cluster_representatives):
            if i not in fetched_ids:
                degen_seq = reverse_translate_degenerate(rep.sequence)
                results.append(NucleotideSequence(
                    seq_id=f"{hallmark_id}_c{i}_degen",
                    nucleotide_seq=degen_seq,
                    protein_seq=rep.sequence,
                    accession="degenerate",
                    description=f"Reverse-translated from {rep.seq_id}",
                    hallmark_id=hallmark_id,
                    cluster_id=i,
                ))

    return sorted(results, key=lambda x: x.cluster_id)

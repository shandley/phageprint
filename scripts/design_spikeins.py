#!/usr/bin/env python3
"""
Design spike-in controls for phageprint panel.

Spike-in controls enable absolute quantification by adding known amounts
of synthetic sequences that are captured alongside real phage targets.

Design requirements:
1. One spike-in per hallmark category (17 total)
2. 120bp length (matches probe length)
3. GC content 45-55% (optimal for hybridization)
4. No homopolymers >4bp
5. Unique sequences (won't match real phage sequences)
6. Include hallmark-specific "barcode" region for identification
"""

import random
import hashlib
from dataclasses import dataclass
from pathlib import Path

# Seed for reproducibility
random.seed(42)

# Hallmark categories
HALLMARKS = [
    "crAss_RNAP",
    "MCP_Sipho",
    "MCP_Podo",
    "MCP_Myo",
    "MCP_crAss",
    "MCP_HK97",
    "MCP_Microviridae",
    "TerL",
    "Int_Tyr",
    "Int_Ser",
    "Holin",
    "Endolysin",
    "Ino_pI",
    "Ino_pVIII",
    "Micro_gpA",
    "Depolymerase",
    "Acr_IE",
]

# Universal spike-in prefix (identifies as synthetic)
# This 20bp sequence is designed to be unique and easily detectable
SPIKE_PREFIX = "CGTATCGCTAGCTACGATCG"  # GC = 60%

# Universal spike-in suffix
SPIKE_SUFFIX = "GATCGATCGTAGCTAGCGAT"  # GC = 50%


@dataclass
class SpikeIn:
    """Spike-in control sequence."""
    hallmark: str
    sequence: str
    gc_content: float
    barcode: str

    @property
    def name(self) -> str:
        return f"SPIKE_{self.hallmark}"

    def to_fasta(self) -> str:
        return f">{self.name}\n{self.sequence}"


def calc_gc(seq: str) -> float:
    """Calculate GC content as fraction."""
    gc = sum(1 for b in seq.upper() if b in "GC")
    return gc / len(seq)


def has_homopolymer(seq: str, max_len: int = 4) -> bool:
    """Check if sequence has homopolymer runs > max_len."""
    for base in "ACGT":
        if base * (max_len + 1) in seq.upper():
            return True
    return False


def generate_random_seq(length: int, target_gc: float = 0.50, tolerance: float = 0.05) -> str:
    """Generate random sequence with target GC content."""
    # Probability of each base to achieve target GC
    gc_prob = target_gc / 2
    at_prob = (1 - target_gc) / 2

    bases = ["A", "T", "G", "C"]
    weights = [at_prob, at_prob, gc_prob, gc_prob]

    max_attempts = 1000
    for _ in range(max_attempts):
        seq = "".join(random.choices(bases, weights=weights, k=length))

        # Check GC content
        gc = calc_gc(seq)
        if abs(gc - target_gc) > tolerance:
            continue

        # Check homopolymers
        if has_homopolymer(seq):
            continue

        return seq

    raise ValueError(f"Could not generate sequence with target GC={target_gc}")


def generate_barcode(hallmark: str, length: int = 20) -> str:
    """Generate hallmark-specific barcode from name hash."""
    # Use hash for deterministic barcode
    h = hashlib.md5(hallmark.encode()).hexdigest()

    # Convert hex to DNA
    hex_to_base = {"0": "A", "1": "A", "2": "A", "3": "A",
                   "4": "T", "5": "T", "6": "T", "7": "T",
                   "8": "G", "9": "G", "a": "G", "b": "G",
                   "c": "C", "d": "C", "e": "C", "f": "C"}

    barcode = "".join(hex_to_base[c] for c in h[:length])

    # Adjust to avoid homopolymers
    barcode_list = list(barcode)
    for i in range(4, len(barcode_list)):
        if barcode_list[i-4:i+1] == [barcode_list[i]] * 5:
            # Replace with different base
            other_bases = [b for b in "ACGT" if b != barcode_list[i]]
            barcode_list[i] = random.choice(other_bases)

    return "".join(barcode_list)


def design_spikein(hallmark: str) -> SpikeIn:
    """Design spike-in for one hallmark category."""
    # Structure: PREFIX (20bp) + BARCODE (20bp) + VARIABLE (60bp) + SUFFIX (20bp) = 120bp

    barcode = generate_barcode(hallmark, length=20)
    variable = generate_random_seq(60, target_gc=0.50)

    sequence = SPIKE_PREFIX + barcode + variable + SPIKE_SUFFIX

    assert len(sequence) == 120, f"Spike-in length {len(sequence)} != 120"

    return SpikeIn(
        hallmark=hallmark,
        sequence=sequence,
        gc_content=calc_gc(sequence),
        barcode=barcode,
    )


def design_all_spikeins() -> list[SpikeIn]:
    """Design spike-ins for all hallmark categories."""
    spikeins = []
    for hallmark in HALLMARKS:
        spike = design_spikein(hallmark)
        spikeins.append(spike)
    return spikeins


def check_uniqueness(spikeins: list[SpikeIn]) -> bool:
    """Verify all spike-in sequences are unique."""
    seqs = [s.sequence for s in spikeins]
    return len(seqs) == len(set(seqs))


def print_summary(spikeins: list[SpikeIn]) -> None:
    """Print summary of spike-in panel."""
    print("=" * 70)
    print("PHAGEPRINT SPIKE-IN CONTROL PANEL")
    print("=" * 70)
    print()
    print(f"Total spike-ins: {len(spikeins)}")
    print(f"Length: 120bp each")
    print()

    gcs = [s.gc_content for s in spikeins]
    print(f"GC content range: {min(gcs)*100:.1f}% - {max(gcs)*100:.1f}%")
    print(f"GC content mean: {sum(gcs)/len(gcs)*100:.1f}%")
    print()

    print("Structure: PREFIX(20bp) + BARCODE(20bp) + VARIABLE(60bp) + SUFFIX(20bp)")
    print(f"  PREFIX:  {SPIKE_PREFIX}")
    print(f"  SUFFIX:  {SPIKE_SUFFIX}")
    print()

    print("-" * 70)
    print(f"{'Hallmark':<20} {'Name':<25} {'GC%':<8} {'Barcode'}")
    print("-" * 70)

    for spike in spikeins:
        print(f"{spike.hallmark:<20} {spike.name:<25} {spike.gc_content*100:>5.1f}%  {spike.barcode}")

    print("-" * 70)


def save_fasta(spikeins: list[SpikeIn], path: Path) -> None:
    """Save spike-ins to FASTA file."""
    with open(path, "w") as f:
        for spike in spikeins:
            f.write(spike.to_fasta() + "\n")
    print(f"\nSaved to: {path}")


def save_tsv(spikeins: list[SpikeIn], path: Path) -> None:
    """Save spike-ins to TSV with metadata."""
    with open(path, "w") as f:
        f.write("spike_id\thallmark\tsequence\tgc_content\tbarcode\n")
        for spike in spikeins:
            f.write(f"{spike.name}\t{spike.hallmark}\t{spike.sequence}\t{spike.gc_content:.4f}\t{spike.barcode}\n")
    print(f"Saved to: {path}")


def main():
    # Design spike-ins
    spikeins = design_all_spikeins()

    # Verify uniqueness
    assert check_uniqueness(spikeins), "Duplicate spike-in sequences found!"

    # Print summary
    print_summary(spikeins)

    # Save outputs
    output_dir = Path(__file__).parent.parent / "data" / "spikeins"
    output_dir.mkdir(parents=True, exist_ok=True)

    save_fasta(spikeins, output_dir / "spikeins.fasta")
    save_tsv(spikeins, output_dir / "spikeins.tsv")

    # Print usage recommendations
    print("\n" + "=" * 70)
    print("USAGE RECOMMENDATIONS")
    print("=" * 70)
    print("""
1. SPIKE-IN AMOUNTS
   - Add spike-ins BEFORE library prep
   - Use equimolar mixture of all 17 spike-ins
   - Target 0.1-1% of total library (adjust based on pilot data)

2. CONCENTRATION LADDER (optional)
   For quantification calibration, prepare 4 spike-in mixes:
   - Mix A: 1x concentration (baseline)
   - Mix B: 0.1x concentration
   - Mix C: 10x concentration
   - Mix D: 100x concentration

3. ANALYSIS
   - Map reads to spike-in sequences
   - Calculate capture efficiency: spike_reads / input_spike_molecules
   - Normalize hallmark counts: (raw_count / spike_count) * spike_input

4. QUALITY CONTROL
   - Spike-in recovery should be >50% of expected
   - CV between technical replicates should be <20%
   - If spike-ins show batch effects, investigate hybridization conditions
""")


if __name__ == "__main__":
    main()

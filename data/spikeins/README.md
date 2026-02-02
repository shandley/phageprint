# Phageprint Spike-In Controls

## Overview

Spike-in controls enable **absolute quantification** of hallmark gene abundances by adding known amounts of synthetic DNA that are captured alongside real phage targets.

## Panel Summary

| Property | Value |
|----------|-------|
| Total spike-ins | 17 (one per hallmark) |
| Length | 120bp each |
| GC content | 47.5% - 54.2% |
| Tm range | 78.8°C - 81.5°C |
| Homopolymers | ≤4bp (all pass) |

## File Descriptions

| File | Description |
|------|-------------|
| `spikeins.fasta` | Spike-in sequences to add to samples |
| `spikeins.tsv` | Spike-ins with metadata (hallmark, barcode, GC) |
| `spikein_probes.fasta` | Capture probes (same as spike-ins) |

## Sequence Design

Each 120bp spike-in has a defined structure:

```
[PREFIX 20bp] + [BARCODE 20bp] + [VARIABLE 60bp] + [SUFFIX 20bp]
     ↓              ↓                 ↓                ↓
  Universal    Hallmark-         Random           Universal
  identifier   specific          (GC-balanced)    identifier
```

- **PREFIX**: `CGTATCGCTAGCTACGATCG` - Identifies reads as spike-in
- **BARCODE**: Unique 20bp per hallmark - Identifies which spike-in
- **VARIABLE**: Random sequence, 45-55% GC
- **SUFFIX**: `GATCGATCGTAGCTAGCGAT` - Confirms spike-in identity

## Spike-In Panel

| Spike-In Name | Hallmark | GC% | Barcode |
|---------------|----------|-----|---------|
| SPIKE_crAss_RNAP | crAss_RNAP | 49.2% | CCAATTACTTTACCTGTCGG |
| SPIKE_MCP_Sipho | MCP_Sipho | 48.3% | ACTAATACAGACGAATAAAA |
| SPIKE_MCP_Podo | MCP_Podo | 49.2% | CGAGACTTAGGCAAGAGCCA |
| SPIKE_MCP_Myo | MCP_Myo | 49.2% | GTAGCTTCAGATTTTAGAGC |
| SPIKE_MCP_crAss | MCP_crAss | 54.2% | ACGCTCGCGCATCTTCGATC |
| SPIKE_MCP_HK97 | MCP_HK97 | 54.2% | GCTGGAGTGTCAGCCGTCGT |
| SPIKE_MCP_Microviridae | MCP_Microviridae | 51.7% | CGCAGTACCGGTACGGACTG |
| SPIKE_TerL | TerL | 51.7% | CCCAGATTTTAAGGAGACAC |
| SPIKE_Int_Tyr | Int_Tyr | 52.5% | AGGCTGCTGCAGAGGTACAT |
| SPIKE_Int_Ser | Int_Ser | 52.5% | CATGAGACGGGCGAACACGC |
| SPIKE_Holin | Holin | 50.0% | TGTATGACGCCGTTTAATTA |
| SPIKE_Endolysin | Endolysin | 52.5% | GGCCGTCGTTGTACTATCAC |
| SPIKE_Ino_pI | Ino_pI | 54.2% | TTCACACGGCGCGAACGGTC |
| SPIKE_Ino_pVIII | Ino_pVIII | 47.5% | CCGCTGGTAAAAGTGTTACA |
| SPIKE_Micro_gpA | Micro_gpA | 50.0% | AACCCCGCTCGGATTCTATA |
| SPIKE_Depolymerase | Depolymerase | 49.2% | TTACTTATATAGGGGTTGGG |
| SPIKE_Acr_IE | Acr_IE | 51.7% | CTTCTAGCGCGGAATTATCG |

## Usage Protocol

### 1. Prepare Spike-In Mix

Synthesize all 17 spike-in sequences (gBlocks, gene synthesis, or oligo assembly) and prepare an equimolar master mix.

**Recommended stock concentration**: 10 nM each spike-in

### 2. Add to Samples

Add spike-in mix to samples **before library prep**:

| Application | Spike-In Amount | Expected Recovery |
|-------------|-----------------|-------------------|
| Pilot optimization | 1% of library | Calibration |
| Standard protocol | 0.1-0.5% of library | Routine quantification |
| Low-input samples | 0.5-1% of library | Better detection |

**Example**: For a 100 ng library → add 0.1-1 ng spike-in mix

### 3. Concentration Ladder (Optional)

For calibration curves, prepare multiple spike-in concentrations:

| Mix | Concentration | Purpose |
|-----|---------------|---------|
| A | 1x (baseline) | Standard reference |
| B | 0.1x | Lower detection limit |
| C | 10x | Linearity check |
| D | 100x | Saturation check |

### 4. Analysis

Map reads to spike-in sequences first, then to hallmark probes:

```bash
# Map to spike-ins
bowtie2 -x spikein_index -U reads.fq | samtools view -F 4 > spikein_hits.bam

# Count spike-in reads
samtools idxstats spikein_hits.bam > spikein_counts.txt
```

### 5. Absolute Quantification

Calculate absolute hallmark abundances:

```
Absolute_count = (Raw_hallmark_count / Spike_read_count) × Spike_input_molecules

Where:
- Raw_hallmark_count = reads mapping to hallmark probes
- Spike_read_count = reads mapping to corresponding spike-in
- Spike_input_molecules = known number of spike-in molecules added
```

## Quality Control

### Expected Metrics

| Metric | Target | Warning | Fail |
|--------|--------|---------|------|
| Spike-in recovery | >50% | 20-50% | <20% |
| CV (technical reps) | <20% | 20-40% | >40% |
| Linearity (R²) | >0.95 | 0.90-0.95 | <0.90 |

### Troubleshooting

| Issue | Possible Cause | Solution |
|-------|----------------|----------|
| Low spike-in recovery | Degradation | Fresh spike-in prep |
| High CV | Pipetting error | Use calibrated pipettes |
| Non-linear response | Saturation | Reduce spike-in amount |
| Batch effects | Hybridization variation | Include controls per batch |

## Ordering Information

The spike-in sequences can be ordered as:

1. **gBlocks** (IDT): Order as 120bp double-stranded fragments
2. **Gene synthesis** (Twist, GenScript): For larger quantities
3. **Oligo assembly**: Order as overlapping oligos and assemble

**Estimated cost**: ~$500-1000 for initial synthesis

## Integration with Probe Panel

The capture probes for spike-ins are included in:

```
probes_with_spikeins.fasta   # 13,484 total (13,467 hallmark + 17 spike-in)
```

**Important**: Order the combined panel for the probes to capture the spike-ins during hybridization.

---

*Generated: February 2026*

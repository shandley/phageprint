# Phageprint

Hybridization probe panel for phage ecology fingerprinting in human microbiomes.

## The Problem

Metagenomic sequencing is the standard approach for studying human phageomes, but it has fundamental limitations for ecological analysis:

| Problem | Impact on Ecology Studies |
|---------|--------------------------|
| **Contamination** | Bacterial DNA, host DNA, reagent contamination |
| **Short contigs** | Phages hard to assemble, fragmented data |
| **Compositional bias** | Relative abundance only, not absolute |
| **Limit of detection** | Rare phages missed |
| **Complexity** | Hard to translate into ecological metrics |
| **Between-study variation** | Results not comparable |

**The core issue:** Most virome studies want to detect ecological disruption (dysbiosis), but metagenomics produces data that's poorly suited for ecological modeling.

## The Solution

Instead of capturing entire phage genomes, target **conserved hallmark genes** that serve as ecological "barcodes":

```
Traditional Metagenomics          Phageprint Approach
-------------------------         ---------------------
Capture everything         ->      Target hallmark genes
Assemble contigs          ->      Detect/quantify markers
Annotate genes            ->      Direct ecological signal
Build complex models      ->      Standardized diversity metrics
```

## Hallmark Gene Panel

Phageprint defines 17 curated hallmark categories across major phage groups:

| Category | Markers | Ecological Signal |
|----------|---------|-------------------|
| **Capsid proteins** | MCP (Sipho, Podo, Myo, crAss, HK97, Microviridae) | Community structure |
| **Terminases** | TerL | Phylogenetic diversity |
| **crAss-specific** | crAss_RNAP | crAss-like abundance |
| **Microviridae** | Micro_gpA | ssDNA phage presence |
| **Inoviridae** | Ino_pI, Ino_pVIII | Filamentous phages |
| **Integrases** | Int_Tyr, Int_Ser | Lysogeny potential |
| **Lysis genes** | Holin, Endolysin | Lytic activity |
| **Host interaction** | Depolymerase, Acr_IE | Phage-host dynamics |

**Final panel**: 13,467 probes (120bp) covering 17 hallmark categories.

## Installation

```bash
# Basic installation
pip install phageprint

# With probe design support (requires probesmith)
pip install phageprint[probes]

# Development installation
git clone https://github.com/shandley/phageprint.git
cd phageprint
pip install -e ".[dev]"
```

## Quick Start

```bash
# View available hallmark genes
phageprint hallmarks list

# View panel information
phageprint hallmarks panel core

# Fetch database annotations
phageprint databases fetch phrogs

# Analyze sequence diversity for a hallmark
phageprint diversity analyze MCP_HK97 --output results/

# Generate probes for a panel
phageprint design amino --panel core --output probes.fasta

# Generate nucleotide probes (with GenBank fetching)
phageprint design nucleotide --panel core --email you@example.com --output probes.fasta
```

## Modules

### Databases
Integrates with three phage protein family databases:
- **PHROGs**: 38,880 phage protein families with functional annotations
- **pVOGs**: ~9,518 prokaryotic virus orthologous groups
- **INPHARED**: Curated phage genome database (monthly updates)

```bash
phageprint databases fetch phrogs
phageprint databases status
phageprint databases search "major capsid protein"
```

### Hallmarks
17 curated hallmark categories with PHROGs/pVOGs mappings:

```bash
phageprint hallmarks list
phageprint hallmarks show MCP_HK97
phageprint hallmarks panel extended --format yaml
```

### Diversity
Sequence clustering and conservation analysis:

```bash
# Assess feasibility for probe/primer design
phageprint diversity analyze TerL --max-sequences 1000

# Analyze entire panel
phageprint diversity panel core --output diversity_report/
```

### Design
Probe generation for hybrid capture:

```bash
# Amino acid probes (from cluster representatives)
phageprint design amino --panel core

# Nucleotide probes (120bp, tiled)
phageprint design nucleotide --panel core --probe-length 120 --tiling 1.5

# Export for synthesis vendors
phageprint design nucleotide --panel core --format twist --output probes.csv
```

## Technical Details

### Viability Assessment

Analysis of the hallmark genes showed high sequence diversity (>30 clusters at 80% identity for most hallmarks), making traditional PCR approaches infeasible. The recommended approach is **hybridization probe capture**:

| Rating | Clusters (80% ID) | Approach |
|--------|-------------------|----------|
| Excellent | <=3 | Single primer pair |
| Good | 4-10 | Degenerate primers |
| Moderate | 11-30 | Multiple primers |
| Difficult | >30 | **Probes recommended** |

### Final Probe Panel

| Component | Count |
|-----------|-------|
| Core hallmark probes | 10,863 |
| TerL supplement (INPHARED) | 2,604 |
| **Total unique probes** | **13,467** |
| Spike-in control probes | 17 |
| **Combined panel** | **13,484** |

### Probe Design Pipeline

1. **Cluster sequences** at 80% identity using MMseqs2
2. **Select representatives** from each cluster
3. **Fetch nucleotide CDS** from GenBank (or reverse-translate)
4. **Tile probes** with configurable overlap (default 1.5x = 33% overlap)
5. **Filter** by GC content and melting temperature
6. **Deduplicate** to remove redundant probes
7. **Export** in vendor formats (Twist, IDT)

### Validation Results

| Criterion | Target | Achieved |
|-----------|--------|----------|
| Genome capture rate | >50% | 74.8% |
| Index precision (10k reads) | CV <20% | 3.6% |
| Human genome specificity | >99% | 99.99% |
| Gut bacteria specificity | >99% | 99.87% |

### Integration with Probesmith

When [probesmith](https://github.com/shandley/probesmith) is installed, phageprint uses it for professional-grade probe design with:
- GC content filtering (30-70%)
- Melting temperature filtering (60-85C)
- Homopolymer detection
- Redundancy optimization

## Project Structure

```
phageprint/
├── src/phageprint/
│   ├── databases/     # PHROGs, pVOGs, INPHARED integration
│   ├── hallmarks/     # Gene definitions and panel management
│   ├── diversity/     # Clustering and conservation analysis
│   ├── design/        # Probe generation and export
│   └── simulation/    # Power analysis and validation
├── data/
│   ├── hallmark_genes.yaml
│   ├── spikeins/      # Spike-in controls for absolute quantification
│   └── supplement/    # Additional probe sequences (TerL, etc.)
├── probes_final_validated.fasta   # Final probe panel (ORDER THIS)
├── probes_with_spikeins.fasta     # Panel with spike-in probes
└── tests/
```

## Key Files

| File | Description |
|------|-------------|
| `probes_final_validated.fasta` | 13,467 probes - ready for ordering |
| `probes_with_spikeins.fasta` | 13,484 probes - includes spike-in capture probes |
| `data/spikeins/spikeins.fasta` | Spike-in sequences to add to samples |
| `docs/VALIDATION_PLAN.md` | Complete validation documentation |

## Related Projects

- **[probesmith](https://github.com/shandley/probesmith)**: Probe design toolkit for hybridization capture
- **[PHROGs](https://phrogs.lmge.uca.fr/)**: Phage protein families database
- **[pVOGs](http://dmk-brain.ecn.uiowa.edu/pVOGs/)**: Prokaryotic virus orthologous groups
- **[INPHARED](https://github.com/RyanCook94/inphared)**: Phage genome database

## Citation

Manuscript in preparation.

## License

MIT

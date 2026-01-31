# Phageprint

Hallmark gene panel for phage ecology fingerprinting in human microbiomes.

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
─────────────────────────         ─────────────────────
Capture everything         →      Target hallmark genes
Assemble contigs          →      Detect/quantify markers
Annotate genes            →      Direct ecological signal
Build complex models      →      Standardized diversity metrics
```

## Hallmark Gene Categories

| Category | Genes | Ecological Signal |
|----------|-------|-------------------|
| **Capsid proteins** | MCP (HK97-fold), VP1 | Community structure |
| **Terminases** | TerL families | Phylogenetic diversity |
| **crAss-specific** | RNAP, PolB | crAss-like abundance |
| **Microviridae** | VP1, gpA | ssDNA phage presence |
| **Inoviridae** | pI, pVIII | Filamentous phages |
| **Integrases** | Tyr/Ser recombinases | Lysogeny potential |
| **Lysis genes** | Holins, endolysins | Lytic activity |

## Technical Approach

Phageprint supports two capture strategies:

### PCR-based (Default)
- ~36-50 hallmark gene targets
- Multiplex PCR or amplicon sequencing
- Lower cost per sample
- Quantitative

### Hybridization Probes (Optional)
- Expanded target set (100-200+)
- Better diversity capture within gene families
- Uses [probesmith](https://github.com/shandley/probesmith) for probe design
- Higher cost, broader capture

## Project Status

**Current phase:** Database exploration and hallmark gene curation

### Roadmap
1. [ ] Explore PHROGs/pVOGs for hallmark gene families
2. [ ] Assess sequence diversity within each family
3. [ ] Define minimal viable gene panel
4. [ ] Design primers (PCR approach)
5. [ ] Optionally: Design probes (hybridization approach)
6. [ ] Validation on existing datasets

## Installation

```bash
# Development installation
pip install -e ".[dev]"
```

## Quick Start

```bash
# Coming soon
phageprint explore-databases
phageprint assess-diversity
phageprint design-primers
```

## Related Projects

- **[probesmith](https://github.com/shandley/probesmith)**: Probe design toolkit (can be used for hybridization approach)
- **[virotaxa](https://github.com/shandley/virotaxa)**: Viral taxonomy selection
- **[PHROGs](https://phrogs.lmge.uca.fr/)**: Phage protein families database
- **[pVOGs](http://dmk-brain.ecn.uiowa.edu/pVOGs/)**: Prokaryotic virus orthologous groups

## Citation

Manuscript in preparation.

## License

MIT

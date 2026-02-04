# Phageprint Project Context

This document provides context for AI assistants and developers working on this project.

## Project Vision

### The Core Insight

Metagenomic sequencing is the wrong tool for phage ecology studies. While metagenomics is useful for discovering phage genes/genomes, it's poorly suited for constructing ecological data structures due to:

- Contamination (bacterial, host, reagent)
- Short contigs (phages hard to assemble)
- Compositional bias (relative abundance only)
- Limit of detection issues
- High complexity for ecological modeling
- Poor reproducibility between studies

**What virome studies actually want:** Ecological disruption signals (phage dysbiosis)

**What metagenomics provides:** Fragmentary, contaminated, compositionally-biased data

### The Implemented Solution

Hybridization capture probes targeting **hallmark genes** as ecological "barcodes" to fingerprint phage communities. This produces:

- Cleaner signal (specific targets)
- Simpler data structure (defined markers)
- Absolute quantification possible (via spike-in controls)
- Standardized panels (comparable across studies)
- Amenable to ecological modeling

## Current Panel Status

**Final Panel**: 13,467 probes covering 17 hallmark categories

| Component | Count |
|-----------|-------|
| Core probes (PHROGs-derived) | 10,863 |
| TerL supplement (INPHARED) | 2,604 |
| **Total hallmark probes** | **13,467** |
| Spike-in capture probes | 17 |
| **Combined panel** | **13,484** |

**Key Files**:
- `probes_final_validated.fasta` - ORDER THIS
- `probes_with_spikeins.fasta` - includes spike-in probes
- `data/spikeins/spikeins.fasta` - spike-in DNA to add to samples

## Biological Framework

### Major Phage Groups in Human Gut

| Group | Prevalence | Hosts | Notes |
|-------|------------|-------|-------|
| **crAss-like** | >50% humans | Bacteroidetes | Most abundant human gut phage |
| **Caudoviricetes** (tailed) | Universal | Diverse | Largest, most diverse group |
| **Microviridae** | Common | Proteobacteria | Small ssDNA, fast replicators |
| **Inoviridae** | Variable | Diverse | Filamentous, often prophages |
| **Temperate prophages** | Universal | All bacteria | Lysogenic reservoir |

### Hallmark Categories (17 total)

| Category | Hallmarks | Probe Count | Ecological Signal |
|----------|-----------|-------------|-------------------|
| Capsid (Sipho) | MCP_Sipho | 3,407 | Siphovirus abundance |
| Capsid (Podo) | MCP_Podo | 1,854 | Podovirus abundance |
| Capsid (Myo) | MCP_Myo | 90 | Myovirus abundance |
| Capsid (crAss) | MCP_crAss | 556 | crAss-type capsid |
| Capsid (HK97) | MCP_HK97 | 202 | Tailed phage diversity |
| Capsid (Micro) | MCP_Microviridae | 824 | Microviridae presence |
| Terminase | TerL | 2,604 | Phylogenetic diversity |
| crAss marker | crAss_RNAP | 2,151 | crAss-like abundance |
| Microviridae | Micro_gpA | 133 | ssDNA phage activity |
| Inoviridae | Ino_pI | 407 | Filamentous phage assembly |
| Inoviridae | Ino_pVIII | 219 | Filamentous phage coat |
| Integrase | Int_Tyr | 370 | Tyrosine integrase (lysogeny) |
| Integrase | Int_Ser | 18 | Serine integrase (lysogeny) |
| Lysis | Holin | 17 | Lysis timing |
| Lysis | Endolysin | 166 | Cell wall degradation |
| Host interaction | Depolymerase | 446 | Capsule degradation |
| Defense | Acr_IE | 3 | Anti-CRISPR |

### Ecological Indices

```
LYSOGENY BURDEN INDEX (LBI)
----------------------------
LBI = (Int_Tyr + Int_Ser) / MCP_total

Interpretation:
  High LBI -> High prophage carriage / lysogenic lifestyle dominant
  Low LBI  -> Lytic phages dominant

crASS INDEX
----------------------------
crAss_idx = crAss_RNAP / MCP_total

Interpretation:
  High -> crAss-like dominance (stable gut marker)
  Low  -> Other phage groups more abundant

LYTIC ACTIVITY INDEX
----------------------------
LAI = (Holin + Endolysin) / MCP_total

Interpretation:
  Baseline level expected (all phages have lysis genes)
  Elevated may indicate active lytic cycle
```

## Validation Summary

| Criterion | Target | Achieved | Status |
|-----------|--------|----------|--------|
| Genome capture rate | >50% | 74.8% | PASS |
| Index precision (10k reads) | CV <20% | 3.6% | PASS |
| Human genome specificity | >99% | 99.99% | PASS |
| Gut bacteria specificity | >99% | 99.87% | PASS |
| Thermodynamic QC | >70% | 77.4% | PASS |

## Project Architecture

```
phageprint/
├── src/phageprint/
│   ├── databases/       # PHROGs, pVOGs fetching and parsing
│   ├── hallmarks/       # Gene family definitions and curation
│   ├── diversity/       # Sequence clustering and conservation analysis
│   ├── design/          # Probe output generation
│   └── simulation/      # Power analysis and validation
├── data/
│   ├── hallmark_genes.yaml  # Curated gene list with metadata
│   ├── spikeins/            # Spike-in controls
│   └── supplement/          # Additional sequences (TerL)
├── docs/
│   ├── BIOLOGY.md           # Detailed biological rationale
│   ├── ARCHITECTURE.md      # Technical design
│   ├── APPROACH.md          # Prophage vs free phage approach
│   └── VALIDATION_PLAN.md   # Complete validation documentation
├── probes_final_validated.fasta  # FINAL PANEL
├── probes_with_spikeins.fasta    # Panel + spike-in probes
└── tests/
```

### Relationship to Other Tools

```
virotaxa              probesmith            phageprint
(viral taxonomy)      (probe design)        (phage ecology)
      |                     |                     |
      |                     |                     |
      +---------------------+---------------------+
                            |
                   Integration:
                   phageprint uses probesmith
                   for probe thermodynamic filtering
```

## Key Design Decisions

### 1. Hybridization Probes (not PCR)

Originally planned for PCR but analysis showed:
- >30 clusters at 80% identity for most hallmarks
- Degenerate primers infeasible
- Hybridization probes capture full diversity

### 2. Ecological Focus

This is NOT about:
- Discovering new phages
- Complete phage genomes
- Maximum sensitivity

This IS about:
- Standardized ecological fingerprints
- Comparable across studies
- Dysbiosis detection
- Tractable data structures

### 3. Known Phage Bias (Accepted)

This approach biases toward known phage groups because:
- Novel phages don't have characterized hallmark genes
- Ecological studies need stable reference framework
- ~75-85% of gut phage diversity is covered
- Discovery is not the goal; ecology is

### 4. Spike-In Controls

17 synthetic sequences (one per hallmark) enable:
- Absolute quantification
- Batch effect normalization
- Quality control

## Honest Limitations

1. **Biased toward known phages**: Novel/uncharacterized phages won't be captured (~15-25%)
2. **May miss highly divergent variants**: Even within known families
3. **Doesn't capture full diversity**: By design (that's the point)
4. **Requires experimental validation**: All computational until tested
5. **Host association indirect**: Tail fiber diversity hard to probe

## Success Criteria (Achieved)

A panel of 17 hallmark categories that:
- Captures major phage ecological guilds (74.8% capture rate)
- Produces semi-quantitative data (CV 3.6% at 10k reads)
- Enables standard diversity metrics
- Works across studies (reproducible)
- Cleaner and simpler than metagenomics

## Related Reading

- Shkoporov & Hill (2019). Bacteriophages of the Human Gut. *Nat Rev Microbiol*
- Dutilh et al. (2014). A highly abundant bacteriophage discovered in crAssphage. *Nat Commun*
- Yutin et al. (2021). Analysis of phage genomes. *Nat Microbiol*
- Gregory et al. (2020). The Gut Virome Database. *Cell Host Microbe*
- Shkoporov et al. (2024). crAssphage phage-plasmid lifestyle. *ISME J*

## Session Continuity

### Current Status: READY FOR PROBE ORDERING

All computational work is complete. The panel has been validated and is ready for synthesis.

### Quick Start for New Session

1. **Check status**: `cat docs/SESSION_STATUS.md`
2. **View panel**: `head probes_final_validated.fasta`
3. **Count probes**: `grep -c ">" probes_final_validated.fasta` (should be 13,467)

### What's Done

- [x] Probe panel design (13,467 probes, 17 hallmarks)
- [x] Cross-hallmark redundancy fixed
- [x] TerL probes regenerated from INPHARED
- [x] Spike-in controls designed (17 sequences)
- [x] Validation studies complete (all pass)
- [x] Documentation updated (no emojis)

### What's Next (User Action Required)

- [ ] Get cost quotes from Twist/IDT
- [ ] Order probes (`probes_final_validated.fasta` or `probes_with_spikeins.fasta`)
- [ ] Order spike-in synthesis (`data/spikeins/spikeins.fasta`)
- [ ] Develop wet lab protocol
- [ ] Build analysis pipeline
- [ ] Run pilot experiment

### Key Commands

```bash
# View final panel
cat probes_final_validated.fasta | head -100

# Count probes per hallmark
cut -f2 probes_final_validated.tsv | sort | uniq -c | sort -rn

# View spike-in sequences
cat data/spikeins/spikeins.fasta

# Check validation results
cat docs/VALIDATION_PLAN.md
cat data/simulation_results.md
```

### Files Ready for Ordering

| Purpose | File |
|---------|------|
| Probes (without spike-in probes) | `probes_final_validated.fasta` |
| Probes (with spike-in probes) | `probes_with_spikeins.fasta` |
| Spike-in DNA sequences | `data/spikeins/spikeins.fasta` |

---

*Last updated: February 2026*

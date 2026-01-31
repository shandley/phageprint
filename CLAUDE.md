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

### The Proposed Solution

Use targeted capture (PCR or hybridization probes) of **hallmark genes** as ecological "barcodes" to fingerprint phage communities. This produces:

- Cleaner signal (specific targets)
- Simpler data structure (defined markers)
- Absolute quantification possible
- Standardized panels (comparable across studies)
- Amenable to ecological modeling

## Biological Framework

### Major Phage Groups in Human Gut

| Group | Prevalence | Hosts | Notes |
|-------|------------|-------|-------|
| **crAss-like** | >50% humans | Bacteroidetes | Most abundant human gut phage |
| **Caudoviricetes** (tailed) | Universal | Diverse | Largest, most diverse group |
| **Microviridae** | Common | Proteobacteria | Small ssDNA, fast replicators |
| **Inoviridae** | Variable | Diverse | Filamentous, often prophages |
| **Temperate prophages** | Universal | All bacteria | Lysogenic reservoir |

### Hallmark Gene Categories

Each category provides different ecological signal:

#### 1. Capsid Proteins (Community Structure)
- **Major Capsid Protein (MCP)**: Most conserved structural protein
  - HK97-fold (most tailed phages)
  - Microviridae VP1-like
  - crAss-specific MCP
  - Inovirus coat proteins (pVIII)
- **Why useful**: Defines phage "type", highly conserved within families

#### 2. Terminases (Phylogenetic Diversity)
- **Large Terminase Subunit (TerL)**: DNA packaging motor
  - Conserved ATPase domain
  - Present in all tailed phages
- **Why useful**: Universal phylogenetic marker for tailed phages

#### 3. Lysogeny Markers (Temperate vs Lytic Balance)
- **Integrases**: Site-specific recombinases
  - Tyrosine recombinases (most common)
  - Serine recombinases
- **Why useful**: Presence indicates temperate lifestyle capacity
- **Ecological signal**: Lysogeny burden, community stability

#### 4. Lysis Genes (Active Infection)
- **Holins**: Membrane proteins (timing)
- **Endolysins**: Peptidoglycan hydrolases
- **Spanins**: Outer membrane disruption
- **Why useful**: Expressed during active lytic cycle
- **Ecological signal**: Phage predation pressure

#### 5. Group-Specific Markers

**crAss-like phages:**
- RNA polymerase (unique, highly diagnostic)
- PolB-type DNA polymerase
- Specific structural proteins

**Microviridae:**
- VP1 (major capsid, pilot protein)
- gpA (replication initiation)

**Inoviridae:**
- pI/pXI (assembly ATPase)
- pIV (secretin)
- pVIII (major coat)

### Ecological Framework

```
                    PHAGE ECOLOGICAL STATE
                            │
        ┌───────────────────┼───────────────────┐
        ▼                   ▼                   ▼
   COMMUNITY            ACTIVITY            FUNCTION
   STRUCTURE            STATE               POTENTIAL
        │                   │                   │
   Capsid/TerL          Lysis genes         Integrases
   markers              (holin, lysin)      (lysogeny)
        │                   │                   │
        ▼                   ▼                   ▼
   Alpha/Beta           Lytic vs            Stability
   diversity            Lysogenic           prediction
```

### Minimal Viable Panel (~36 genes)

| Category | Genes | Count |
|----------|-------|-------|
| Tailed phage MCPs | HK97-fold variants | ~10 |
| Terminases | TerL families | ~5 |
| crAss-specific | RNAP, PolB | ~5 |
| Microviridae | VP1, gpA | ~3 |
| Inoviridae | pI, pVIII | ~3 |
| Integrases | Tyr/Ser recombinases | ~5 |
| Lysis | Holins, endolysins | ~5 |
| **Total** | | **~36** |

## Technical Approach

### PCR vs Hybridization Decision

| Factor | PCR | Hybridization |
|--------|-----|---------------|
| ~36 targets | Ideal | Overkill |
| ~200+ targets | Difficult | Better fit |
| Diverse gene families | Degenerate primers tricky | Multiple probes work |
| Cost per sample | Lower (~$5-20) | Higher (~$50-100) |
| Quantitation | Excellent | Semi-quantitative |
| Novel variants | May miss | Better capture |

**Current plan:** Design for PCR first (~36-50 targets), but architecture supports expansion to hybridization probes if needed.

### Database Resources

| Database | Content | URL |
|----------|---------|-----|
| **PHROGs** | Curated phage protein families | https://phrogs.lmge.uca.fr/ |
| **pVOGs** | Prokaryotic virus orthologous groups | http://dmk-brain.ecn.uiowa.edu/pVOGs/ |
| **INPHARED** | Phage genome database | https://github.com/RyanCook94/inphared |
| **ICTV** | Official taxonomy | https://ictv.global/ |

### Key Questions to Answer

1. **How conserved are hallmark genes within families?**
   - Need to assess sequence diversity in PHROGs/pVOGs
   - Determines whether degenerate primers are feasible

2. **Can we capture crAss diversity?**
   - Multiple crAss-like clades now recognized
   - Need representative markers for each

3. **What about novel/uncharacterized phages?**
   - This approach biases toward known groups
   - Acceptable tradeoff for ecological standardization?

4. **Integrase diversity**
   - Highly diverse family
   - May need multiple primer sets or probes

## Project Architecture

```
phageprint/
├── src/phageprint/
│   ├── databases/       # PHROGs, pVOGs fetching and parsing
│   ├── hallmarks/       # Gene family definitions and curation
│   ├── diversity/       # Sequence clustering and conservation analysis
│   └── design/          # Primer or probe output generation
├── data/
│   └── hallmark_genes.yaml  # Curated gene list with metadata
├── docs/
│   ├── BIOLOGY.md       # Detailed biological rationale
│   └── ARCHITECTURE.md  # Technical design
└── tests/
```

### Relationship to Other Tools

```
virotaxa              probesmith            phageprint
(viral taxonomy)      (probe design)        (phage ecology)
      │                     │                     │
      │                     │                     │
      └─────────────────────┴─────────────────────┘
                            │
                   Optional integration:
                   phageprint can use probesmith
                   if hybridization approach selected
```

## Development Priorities

### Phase 1: Database Exploration (Current)
- Fetch and parse PHROGs database
- Fetch and parse pVOGs database
- Identify hallmark gene families
- Assess sequence diversity within families

### Phase 2: Panel Design
- Define minimal gene panel
- Assess primer/probe feasibility
- Generate candidate sequences

### Phase 3: Validation
- In silico testing on existing datasets
- Sensitivity/specificity estimates

### Phase 4: Ecological Tools
- Diversity metric calculations
- Dysbiosis scoring
- Visualization

## Key Design Decisions

### 1. PCR-First Approach
Start with PCR-compatible design because:
- Lower cost enables larger studies
- Quantitative data
- Simpler workflow
- ~36 targets is manageable

Can expand to hybridization probes later if needed.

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

### 3. Known Phage Bias
Accepting that this approach biases toward known phage groups because:
- Novel phages don't have characterized hallmark genes
- Ecological studies need stable reference framework
- Discovery is not the goal; ecology is

## Honest Limitations

1. **Biased toward known phages**: Novel/uncharacterized phages won't be captured
2. **May miss highly divergent variants**: Even within known families
3. **Doesn't capture full diversity**: By design (that's the point)
4. **Requires validation**: All computational until tested experimentally
5. **Host association indirect**: Tail fiber diversity hard to probe

## Success Criteria

A panel of ~36-50 hallmark genes that:
- Captures major phage ecological guilds
- Produces quantitative or semi-quantitative data
- Enables standard diversity metrics
- Works across studies (reproducible)
- Cleaner and simpler than metagenomics

## Related Reading

- Shkoporov & Hill (2019). Bacteriophages of the Human Gut. *Nat Rev Microbiol*
- Dutilh et al. (2014). A highly abundant bacteriophage discovered in crAssphage. *Nat Commun*
- Yutin et al. (2021). Analysis of phage genomes. *Nat Microbiol*
- Gregory et al. (2020). The Gut Virome Database. *Cell Host Microbe*

---

*Last updated: January 2026*

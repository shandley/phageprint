# Phageprint: Hybridization Probe Approach for Phage Ecology

## Executive Summary

Phageprint uses hybridization capture probes targeting phage hallmark genes to provide **quantitative, standardized ecological fingerprinting** of phage communities. Unlike shotgun metagenomics, which produces fragmentary and compositionally-biased data, this approach generates defined multivariate indices for detecting phage dysbiosis.

## The Problem with Current Approaches

| Approach | Limitation |
|----------|------------|
| VLP metagenomics | Requires specialized prep; still produces contig "mess" |
| Total metagenomics | Dominated by bacterial DNA; phage signal buried |
| Amplicon (e.g., TerL) | Single marker; misses ecological complexity |
| Assembly-based | Variable completeness; relative abundance only |

**What virome studies actually need**: Quantitative, reproducible markers that capture ecological state—not fragmentary genome assemblies.

## The Phageprint Solution

### Core Concept

Target **hallmark genes** as ecological "barcodes":
- Defined probe panel (~15,000 probes, 36 hallmarks)
- Captures major phage ecological guilds
- Enables absolute quantification via spike-in controls
- Produces multivariate ecological indices

### Hallmark Categories

| Category | Markers | Ecological Signal |
|----------|---------|-------------------|
| **STRUCTURE** | MCP variants, TerL | Community composition (α/β diversity) |
| **LYSOGENY** | Int_Tyr, Int_Ser | Temperate vs lytic balance |
| **LYSIS** | Holin, Endolysin | Active infection pressure |
| **GROUP-SPECIFIC** | crAss_RNAP, Micro_gpA, Ino markers | Taxon-specific abundance |
| **HOST INTERACTION** | Depolymerase, Acr | Phage-host coevolution |

## Distinguishing Prophage vs Free Phage

A key challenge: from a mixed metagenome, how do we distinguish integrated prophages from free phage particles?

### Key Finding: crAssphage Does NOT Integrate

The most abundant human gut phage family (crAss-like/Crassvirales) does **not** form prophages. They persist as extrachromosomal "phage-plasmids" ([Shkoporov et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10983915/)).

**Implication**: All crAss signal = free phage. No prophage disambiguation needed for the dominant phage group.

### Strategy: Hallmark Ratio Analysis

Rather than physical separation, use **ratios between hallmark categories** to infer integration state:

```
LYSOGENY BURDEN INDEX
──────────────────────────────────────────────────────────
LBI = (Int_Tyr + Int_Ser) / (MCP_total)

Interpretation:
  High LBI → High prophage carriage / lysogenic lifestyle dominant
  Low LBI  → Lytic phages dominant (many lytic phages lack integrases)
```

```
crASS INDEX
──────────────────────────────────────────────────────────
crAss_idx = crAss_RNAP / MCP_total

Interpretation:
  High → crAss-like dominance (obligately lytic-like, no prophages)
  Low  → Other phage groups more abundant
```

```
LYTIC ACTIVITY INDEX
──────────────────────────────────────────────────────────
LAI = (Holin + Endolysin) / MCP_total

Interpretation:
  Baseline level expected (all phages have lysis genes)
  Elevated may indicate active lytic cycle
  Compare to host bacterial abundance for context
```

### Future Enhancement: att Site Probes

For phages with characterized attachment sites, we can design **junction-spanning probes**:

| Probe Type | Target | Detects |
|------------|--------|---------|
| attP-spanning | Phage att site (circular form) | FREE phage only |
| attL/attR-spanning | Phage-bacterial junction | INTEGRATED prophage only |

**Integration State Index**:
```
ISI = attP_signal / (attP_signal + attLR_signal)

ISI → 1.0 : Mostly free/circular phage
ISI → 0.0 : Mostly integrated prophage
ISI → 0.5 : Mixed / actively inducing
```

Currently feasible for:
- Lambda-family phages (E. coli)
- Lactobacillus phages (phi_adh, mv4)
- Enterococcus phages (phiEf11)

Not yet feasible for most Bacteroides prophages (att sites uncharacterized).

## Sample Workflow

### Without VLP Prep (Mixed Metagenome)

```
Stool/Sample
     │
     ▼
DNA Extraction (total DNA)
     │
     ▼
Library Prep + Spike-in Controls
     │
     ▼
Hybridization Capture (Phageprint probes)
     │
     ▼
Sequencing
     │
     ▼
Quantification Pipeline
     │
     ├──► Hallmark Counts (absolute via spike-ins)
     ├──► Ecological Indices (LBI, crAss_idx, etc.)
     └──► Dysbiosis Score (vs healthy reference)
```

### With VLP Prep (Enhanced Specificity)

```
Stool/Sample
     │
     ▼
VLP Extraction ──────► Removes bacterial cells/chromosomes
     │
     ▼
Viral DNA
     │
     ▼
Hybridization Capture ──────► Enriches hallmark genes
     │
     ▼
Sequencing
     │
     ▼
Analysis
```

VLP prep provides physical separation, making the bacterial cross-reactivity non-issue. Prophage signal in VLP prep = induced/packaged phage (biologically meaningful).

## Probe Panel Summary

### Current Panel (v1.0)

| Component | Probes | Description |
|-----------|--------|-------------|
| Core (PHROGs-based) | 12,580 | 19 hallmarks from PHROGs database |
| Supplement (INPHARED) | 2,299 | Holin, Int_Ser, MCP_HK97 from genomes |
| **Total** | **14,879** | Before specificity filtering |
| **Filtered** | **14,859** | After removing bacterial cross-reactive |

### Specificity

| Check | Result |
|-------|--------|
| Human genome (GRCh38) | 1 hit (LOW risk) |
| Gut bacteria (8 species) | 19 HIGH risk excluded |
| **Final specificity** | **99.87%** |

### Coverage

| Hallmark | INPHARED Coverage |
|----------|-------------------|
| Holin | 62.8% |
| Int_Ser | 67.1% |
| MCP_HK97 | 52.8% |
| Most others | 80-100% |

## Ecological Indices

### Proposed Phageprint Index Panel

```
PHAGEPRINT ECOLOGICAL FINGERPRINT

1. COMMUNITY COMPOSITION
   ├── MCP_diversity    = Shannon index across MCP variants
   ├── Phage_richness   = Number of hallmark clusters detected
   └── Evenness         = Distribution across hallmarks

2. COMMUNITY STRUCTURE
   ├── crAss_dominance  = crAss_RNAP / MCP_total
   ├── Micro_fraction   = Microviridae markers / MCP_total
   └── Ino_fraction     = Inoviridae markers / MCP_total

3. LIFESTYLE BALANCE
   ├── Lysogeny_burden  = Integrases / MCP_total
   └── Lytic_pressure   = Lysis_genes / MCP_total

4. DYSBIOSIS SCORE
   └── Multivariate distance from healthy reference distribution
```

## Advantages Over Metagenomics

| Feature | Metagenomics | Phageprint |
|---------|--------------|------------|
| Quantification | Relative (compositional) | Absolute (spike-ins) |
| Reproducibility | Variable (assembly-dependent) | Standardized (defined targets) |
| Cross-study comparison | Difficult | Direct comparison possible |
| Data complexity | High (thousands of contigs) | Low (36 indices) |
| Cost per sample | $100-300 | $50-150 (estimated) |
| Analysis burden | Heavy bioinformatics | Simple counting |

## Limitations

1. **Biased toward known phages**: Novel/uncharacterized phages not captured
2. **Coverage gaps**: 50-70% coverage for some hallmarks
3. **No genome assembly**: Cannot discover new phage genes
4. **Prophage ambiguity**: Ratio-based inference, not direct measurement (except with att probes or VLP prep)

## References

- Shkoporov & Hill (2019). Bacteriophages of the Human Gut. *Nat Rev Microbiol*
- Dutilh et al. (2014). crAssphage discovery. *Nat Commun*
- Shkoporov et al. (2024). crAssphage phage-plasmid lifestyle. *ISME J*
- Gregory et al. (2020). Gut Virome Database. *Cell Host Microbe*

---

*Document version: 1.0*
*Last updated: February 2026*

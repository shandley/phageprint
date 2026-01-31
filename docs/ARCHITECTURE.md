# Phageprint Architecture

## Overview

Phageprint is a toolkit for designing hallmark gene panels to fingerprint phage communities. The primary output is a set of primers (for PCR) or probes (for hybridization capture) targeting conserved phage genes.

## System Architecture

```
┌─────────────────────────────────────────────────────────────────────┐
│                         PHAGEPRINT                                   │
├─────────────────────────────────────────────────────────────────────┤
│                                                                     │
│  ┌──────────────┐   ┌──────────────┐   ┌──────────────┐            │
│  │  DATABASES   │   │  HALLMARKS   │   │  DIVERSITY   │            │
│  │              │   │              │   │              │            │
│  │ • PHROGs     │──▶│ • Gene       │──▶│ • Sequence   │            │
│  │ • pVOGs      │   │   families   │   │   clustering │            │
│  │ • INPHARED   │   │ • Curation   │   │ • Conservation│           │
│  │              │   │ • Metadata   │   │   analysis   │            │
│  └──────────────┘   └──────────────┘   └──────────────┘            │
│                                               │                     │
│                                               ▼                     │
│                                        ┌──────────────┐            │
│                                        │    DESIGN    │            │
│                                        │              │            │
│                                        │ • Primers    │            │
│                                        │ • Probes     │            │
│                                        │ • Validation │            │
│                                        └──────────────┘            │
│                                               │                     │
│         ┌─────────────────────────────────────┘                    │
│         │                                                           │
│         ▼                                                           │
│  ┌──────────────┐                    ┌──────────────┐              │
│  │   PRIMERS    │      OR            │    PROBES    │              │
│  │  (PCR mode)  │                    │  (Capture)   │              │
│  │              │                    │              │              │
│  │ ~36-50       │                    │ ~200+        │              │
│  │ targets      │                    │ targets      │              │
│  └──────────────┘                    └──────────────┘              │
│                                             │                       │
│                                             ▼                       │
│                                      ┌──────────────┐              │
│                                      │  PROBESMITH  │              │
│                                      │ (optional)   │              │
│                                      └──────────────┘              │
│                                                                     │
└─────────────────────────────────────────────────────────────────────┘
```

## Module Structure

```
phageprint/
├── src/phageprint/
│   ├── __init__.py
│   ├── cli.py                 # Command-line interface
│   │
│   ├── databases/             # Database fetching and parsing
│   │   ├── __init__.py
│   │   ├── phrogs.py          # PHROGs database integration
│   │   ├── pvogs.py           # pVOGs database integration
│   │   └── inphared.py        # INPHARED genome database
│   │
│   ├── hallmarks/             # Hallmark gene definitions
│   │   ├── __init__.py
│   │   ├── families.py        # Gene family definitions
│   │   ├── curate.py          # Manual curation tools
│   │   └── metadata.py        # Gene annotations
│   │
│   ├── diversity/             # Sequence analysis
│   │   ├── __init__.py
│   │   ├── clustering.py      # Sequence clustering
│   │   ├── conservation.py    # Conservation scoring
│   │   └── alignment.py       # Multiple sequence alignment
│   │
│   └── design/                # Primer/probe design
│       ├── __init__.py
│       ├── primers.py         # PCR primer design
│       ├── probes.py          # Hybridization probe design
│       └── validate.py        # In silico validation
│
├── data/
│   ├── hallmark_genes.yaml    # Curated hallmark gene list
│   ├── phrogs_mapping.tsv     # PHROG to hallmark mapping
│   └── primers/               # Generated primer sets
│
├── docs/
│   ├── BIOLOGY.md             # Biological rationale
│   └── ARCHITECTURE.md        # This file
│
└── tests/
    ├── test_databases.py
    ├── test_hallmarks.py
    ├── test_diversity.py
    └── test_design.py
```

## Data Flow

### Phase 1: Database Integration

```
PHROGs API          pVOGs files         INPHARED
    │                   │                   │
    ▼                   ▼                   ▼
┌─────────────────────────────────────────────┐
│           Unified Gene Database              │
│                                             │
│  gene_id | family | function | sequences   │
└─────────────────────────────────────────────┘
```

### Phase 2: Hallmark Identification

```
Unified Database
       │
       ▼
┌─────────────────┐
│ Filter by       │
│ function:       │
│ • Capsid        │
│ • Terminase     │
│ • Integrase     │
│ • Lysis         │
│ • etc.          │
└────────┬────────┘
         │
         ▼
┌─────────────────┐
│ Curated         │
│ Hallmark        │
│ Gene List       │
└─────────────────┘
```

### Phase 3: Diversity Assessment

```
Hallmark Gene List
       │
       ▼
┌─────────────────────────────────────┐
│ For each gene family:               │
│                                     │
│ 1. Fetch all sequences              │
│ 2. Cluster at 70/80/90% identity    │
│ 3. Calculate conservation           │
│ 4. Identify conserved regions       │
│ 5. Assess primer/probe feasibility  │
└─────────────────────────────────────┘
       │
       ▼
┌─────────────────┐
│ Feasibility     │
│ Report          │
│                 │
│ • Can primer?   │
│ • Need probes?  │
│ • How many?     │
└─────────────────┘
```

### Phase 4: Design Output

```
Feasibility Report
       │
       ├──────────────────────┐
       │                      │
       ▼                      ▼
┌─────────────────┐   ┌─────────────────┐
│ PCR Mode        │   │ Probe Mode      │
│                 │   │                 │
│ • Primer3       │   │ • probesmith    │
│ • Degenerate    │   │ • Multiple      │
│ • Multiplex     │   │   probes/gene   │
└────────┬────────┘   └────────┬────────┘
         │                     │
         ▼                     ▼
   primers.fasta         probes.tsv
```

## CLI Design

```bash
# Database operations
phageprint databases fetch           # Download PHROGs, pVOGs
phageprint databases status          # Show database versions
phageprint databases search QUERY    # Search for gene families

# Hallmark curation
phageprint hallmarks list            # List defined hallmark families
phageprint hallmarks add PHROG_ID    # Add to hallmark list
phageprint hallmarks export          # Export hallmark definitions

# Diversity analysis
phageprint diversity analyze FAMILY  # Analyze one gene family
phageprint diversity report          # Full diversity report
phageprint diversity feasibility     # Primer/probe feasibility

# Design
phageprint design primers            # Generate PCR primers
phageprint design probes             # Generate hybridization probes
phageprint design validate           # In silico validation
```

## Configuration

### hallmark_genes.yaml

```yaml
# Hallmark gene definitions
hallmark_genes:
  capsid:
    - name: "MCP_HK97"
      phrogs: [1, 2, 3]  # PHROG IDs
      function: "Major capsid protein, HK97-fold"
      ecological_signal: "Tailed phage presence"

    - name: "MCP_Microviridae"
      phrogs: [100, 101]
      function: "Microviridae major capsid"
      ecological_signal: "ssDNA phage presence"

  terminase:
    - name: "TerL_P22"
      phrogs: [50, 51, 52]
      function: "Large terminase, P22-type"
      ecological_signal: "Headful packaging phages"

  integrase:
    - name: "Int_Tyr"
      phrogs: [200, 201]
      function: "Tyrosine recombinase"
      ecological_signal: "Lysogeny potential"

  lysis:
    - name: "Holin"
      phrogs: [300, 301, 302]
      function: "Holin"
      ecological_signal: "Lytic activity"

  crass_specific:
    - name: "crAss_RNAP"
      phrogs: [500]
      function: "crAss-like RNA polymerase"
      ecological_signal: "crAss-like phage abundance"
```

## Integration with Probesmith

If hybridization probes are selected, phageprint can use probesmith:

```python
from phageprint.design import generate_probe_sequences
from probesmith.pipeline import run_from_sequences

# Generate target sequences from hallmark genes
sequences = generate_probe_sequences(hallmark_genes)

# Run probesmith pipeline
result = run_from_sequences(
    sequences=sequences,
    output_dir="probes/",
    config=PipelineConfig(
        tiling_density=2.0,  # Higher for short targets
        probe_length=120,
    ),
)
```

## Testing Strategy

### Unit Tests
- Database parsing
- Sequence clustering
- Conservation calculations
- Primer design logic

### Integration Tests
- Full pipeline from database to primers
- Probesmith integration (if used)

### Validation Tests
- In silico PCR against reference genomes
- Coverage assessment against known phage datasets

## Future Extensions

### Phase 2: Ecology Module
```
phageprint/
└── src/phageprint/
    └── ecology/
        ├── diversity.py      # Alpha/beta diversity
        ├── dysbiosis.py      # Dysbiosis scoring
        └── visualization.py  # Plots and reports
```

### Phase 3: Analysis Pipeline
- Post-sequencing analysis
- Read mapping to hallmark genes
- Abundance quantification
- Statistical comparisons

---

*Architecture document - January 2026*

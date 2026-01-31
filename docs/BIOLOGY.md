# Biological Rationale for Phageprint

## The Problem with Metagenomics for Phage Ecology

### What Virome Studies Want

Most human virome studies aim to answer ecological questions:
- Is the phage community disrupted in disease vs health?
- Are there diversity differences between populations?
- What is the lytic vs lysogenic balance?
- Are specific phage guilds enriched or depleted?

### What Metagenomics Provides

Metagenomic sequencing produces:
- Millions of short reads
- Fragmentary assemblies
- Contaminated datasets (host, bacterial, reagent)
- Compositional (relative) abundance data
- Complex annotation challenges

### The Mismatch

| Ecological Question | Metagenomics Challenge |
|---------------------|----------------------|
| Alpha diversity | How to define OTUs for phages? |
| Beta diversity | Compositional bias, batch effects |
| Dysbiosis detection | What's the reference "normal"? |
| Cross-study comparison | Different methods, databases |
| Temporal dynamics | Limit of detection issues |

## The Hallmark Gene Approach

### Core Concept

Instead of capturing everything, target conserved genes that serve as ecological "barcodes":

```
METAGENOMICS                    HALLMARK GENES
─────────────────────           ─────────────────────
Shotgun everything       →      Target specific markers
Hope to assemble        →      Direct detection
Complex annotation      →      Pre-defined targets
Custom analysis         →      Standardized metrics
Study-specific         →      Comparable across studies
```

### Why Hallmark Genes Work

1. **Conserved within phage families**: Allows probe/primer design
2. **Diagnostic for phage types**: Provides taxonomic signal
3. **Functionally meaningful**: Ecological interpretation
4. **Quantifiable**: Enables absolute abundance
5. **Standardizable**: Same panel across studies

## Human Gut Phage Landscape

### Dominant Phage Groups

#### 1. crAss-like Phages (Crassvirales)
- **Prevalence**: >50% of humans harbor crAss-like phages
- **Abundance**: Can be >90% of gut virome reads
- **Hosts**: Bacteroidetes (primarily *Bacteroides*)
- **Characteristics**:
  - ~97 kb dsDNA genomes
  - Unique RNA polymerase
  - Highly stable in individuals
  - Variable between individuals
- **Ecological significance**: Marker of stable gut microbiome

#### 2. Tailed Phages (Caudoviricetes)
- **Prevalence**: Universal in human gut
- **Diversity**: Thousands of species
- **Former classification**: Siphoviridae, Myoviridae, Podoviridae (now deprecated)
- **Hosts**: Diverse bacteria
- **Characteristics**:
  - dsDNA genomes (15-500+ kb)
  - HK97-fold capsid protein
  - Terminase-mediated DNA packaging
  - Both lytic and temperate lifestyles
- **Ecological significance**: Main drivers of phage-bacteria dynamics

#### 3. Microviridae
- **Prevalence**: Common but lower abundance
- **Hosts**: Primarily Proteobacteria (Enterobacteriaceae)
- **Characteristics**:
  - Small circular ssDNA (~5-6 kb)
  - Icosahedral capsid (VP1)
  - Rapid replication
  - Exclusively lytic
- **Ecological significance**: Indicator of Proteobacteria populations

#### 4. Inoviridae (Filamentous Phages)
- **Prevalence**: Variable, often as prophages
- **Hosts**: Diverse, many Gram-negatives
- **Characteristics**:
  - Circular ssDNA (~6-12 kb)
  - Filamentous morphology
  - Non-lytic (secreted)
  - Often carry virulence factors
- **Ecological significance**: Associated with pathogenicity islands

#### 5. Temperate Prophages
- **Prevalence**: Universal (most gut bacteria carry prophages)
- **Characteristics**:
  - Integrated into bacterial chromosomes
  - Can be induced to lytic cycle
  - Carry accessory genes
- **Ecological significance**: Lysogenic reservoir, horizontal gene transfer

## Hallmark Gene Families

### Category 1: Capsid Proteins

#### Major Capsid Protein (MCP)
The most conserved structural protein in phages.

**HK97-fold MCP** (Tailed phages)
- Named after phage HK97 structure
- Characteristic fold found in all Caudoviricetes
- Highly conserved core, variable decoration
- PHROGs: Multiple families

**Microviridae VP1**
- Pilot protein / major capsid
- Conserved within family
- Distinct from HK97-fold
- PHROGs: phrog_XXX (TBD)

**crAss-like MCP**
- Distinct from other tailed phages
- Diagnostic for crAss-like phages
- Multiple subfamilies

**Inovirus coat (pVIII)**
- Major coat protein
- Thousands of copies per virion
- Well-conserved

#### Ecological Signal
- Presence/absence indicates phage types present
- Relative abundance indicates community composition
- Diversity within family indicates strain diversity

### Category 2: DNA Packaging (Terminases)

#### Large Terminase Subunit (TerL)
- ATP-dependent DNA translocase
- Packages DNA into capsid
- Present in ALL tailed phages
- Highly conserved ATPase domain

**Terminase Types:**
- P22-like (headful packaging)
- Lambda-like (cos site packaging)
- T4-like (large, complex)
- Mu-like (transposition)

#### Ecological Signal
- Phylogenetic diversity of tailed phages
- Complements MCP data
- More conserved than MCP in some groups

### Category 3: Lysogeny Markers

#### Integrases
Site-specific recombinases that integrate phage into chromosome.

**Tyrosine Recombinases**
- Most common phage integrases
- Lambda-type mechanism
- Conserved active site

**Serine Recombinases**
- Less common but important
- Different mechanism
- Found in some temperate phages

#### Ecological Signal
- **High integrase abundance** = lysogenic community
- **Low integrase abundance** = predominantly lytic
- Ratio to lysis genes = lysogenic/lytic balance

### Category 4: Lysis Genes

#### Holins
- Membrane proteins
- Control timing of lysis
- Highly diverse sequences, conserved function

#### Endolysins
- Peptidoglycan hydrolases
- Diverse enzymatic activities
- More conserved than holins

#### Spanins
- Outer membrane disruption
- Required for Gram-negative hosts
- Less characterized

#### Ecological Signal
- Presence = active lytic infections
- Abundance = predation pressure
- Ratio to integrases = activity state

### Category 5: Group-Specific Markers

#### crAss-like RNAP
- Unique RNA polymerase
- Not found in other phages
- Highly diagnostic
- Multiple subunits

#### crAss-like PolB
- DNA polymerase B family
- Characteristic of crAss-like
- Well-conserved

#### Microviridae gpA
- Replication initiation protein
- Essential for rolling circle replication
- Conserved within family

#### Inovirus pI/pXI
- Assembly ATPase
- Required for virion secretion
- Diagnostic for filamentous phages

## Constructing Ecological Metrics

### Alpha Diversity
**From hallmark genes:**
- Number of distinct MCP types detected
- Shannon diversity of marker abundances
- Phylogenetic diversity from terminases

### Beta Diversity
**From hallmark genes:**
- Bray-Curtis on marker abundances
- Jaccard on presence/absence
- UniFrac-like on terminase phylogeny

### Dysbiosis Indicators
**Potential markers:**
- crAss-like abundance (stability marker)
- Lysis:Integrase ratio (activity state)
- Proteobacteria phage markers (Microviridae)
- Diversity reduction

### Functional Potential
**Inferences:**
- Lysogenic burden (integrases)
- Lytic activity (lysis genes)
- Host range breadth (MCP diversity)

## Database Resources

### PHROGs (Prokaryotic Virus Remote Homologous Groups)
- URL: https://phrogs.lmge.uca.fr/
- Content: Clustered phage protein families
- Annotation: Functional categories
- Use: Primary source for hallmark gene identification

### pVOGs (Prokaryotic Virus Orthologous Groups)
- URL: http://dmk-brain.ecn.uiowa.edu/pVOGs/
- Content: Orthologous groups from phage genomes
- Use: Cross-reference, broader clustering

### INPHARED
- URL: https://github.com/RyanCook94/inphared
- Content: Curated phage genomes with annotations
- Use: Representative sequences for each family

### ICTV Taxonomy
- URL: https://ictv.global/
- Content: Official phage taxonomy
- Use: Nomenclature, family definitions

## Key Uncertainties

### 1. Within-Family Diversity
- How much sequence variation within each hallmark gene family?
- Can degenerate primers capture all variants?
- Need empirical assessment from database analysis

### 2. crAss-like Clades
- Multiple clades now recognized (Alpha, Beta, Gamma, Delta, etc.)
- Do they share hallmark genes?
- May need multiple markers per clade

### 3. Novel Phages
- Estimated 50%+ of gut phages are uncharacterized
- These won't have known hallmark genes
- Acceptable tradeoff for ecological standardization

### 4. Prophage Expression
- Integrated prophages carry hallmark genes
- DNA-based detection doesn't distinguish integrated vs active
- May need RNA-based approach for activity

## References

1. Shkoporov AN, Hill C. (2019). Bacteriophages of the Human Gut: The "Known Unknown" of the Microbiome. *Cell Host Microbe*. 25(2):195-209.

2. Dutilh BE, et al. (2014). A highly abundant bacteriophage discovered in the unknown sequences of human faecal metagenomes. *Nat Commun*. 5:4498.

3. Yutin N, et al. (2021). Analysis of metagenome-assembled viral genomes from the human gut reveals diverse putative CrAss-like phages with unique genomic features. *Nat Commun*. 12:1044.

4. Gregory AC, et al. (2020). The Gut Virome Database Reveals Age-Dependent Patterns of Virome Diversity in the Human Gut. *Cell Host Microbe*. 28(5):724-740.

5. Terzian P, et al. (2021). PHROG: families of prokaryotic virus proteins clustered using remote homology. *NAR Genomics Bioinformatics*. 3(3):lqab067.

6. Grazziotin AL, et al. (2017). Prokaryotic Virus Orthologous Groups (pVOGs): a resource for comparative genomics and protein family annotation. *Nucleic Acids Res*. 45(D1):D491-D498.

"""Hallmark gene family definitions.

This module defines the ~36 hallmark genes used for phage ecological
fingerprinting. Each hallmark represents a conserved gene family that
serves as a marker for phage community structure, activity, or function.

The hallmarks are organized into ecological categories:
- Structure: Capsid proteins, terminases (community composition)
- Lysogeny: Integrases (temperate vs lytic balance)
- Lysis: Holins, endolysins (active infection pressure)
- Group-specific: Markers for crAss-like, Microviridae, Inoviridae
"""

from dataclasses import dataclass, field
from enum import Enum


class EcologicalCategory(str, Enum):
    """Ecological role of the hallmark gene."""

    STRUCTURE = "structure"  # Community composition markers
    LYSOGENY = "lysogeny"  # Temperate/lytic balance
    LYSIS = "lysis"  # Active infection markers
    GROUP_SPECIFIC = "group_specific"  # Taxon-specific markers


class PhageGroup(str, Enum):
    """Major phage groups in the human gut."""

    CAUDOVIRICETES = "caudoviricetes"  # Tailed phages (most diverse)
    CRASS_LIKE = "crass_like"  # crAss-like phages (most abundant)
    MICROVIRIDAE = "microviridae"  # Small ssDNA phages
    INOVIRIDAE = "inoviridae"  # Filamentous phages
    UNIVERSAL = "universal"  # Present across groups


@dataclass
class HallmarkGene:
    """Definition of a hallmark gene family.

    Attributes:
        id: Unique identifier (e.g., "MCP_HK97", "TerL")
        name: Human-readable name
        description: Detailed description of the gene function
        category: Ecological category
        target_groups: Which phage groups this marker targets
        keywords: Search terms for database matching
        phrogs: List of matching PHROG IDs
        pvogs: List of matching pVOG IDs
        priority: Panel priority (1=essential, 2=important, 3=supplementary)
        notes: Additional notes about the marker
    """

    id: str
    name: str
    description: str
    category: EcologicalCategory
    target_groups: list[PhageGroup]
    keywords: list[str]
    phrogs: list[str] = field(default_factory=list)
    pvogs: list[str] = field(default_factory=list)
    priority: int = 1
    notes: str = ""

    def __str__(self) -> str:
        return f"{self.id}: {self.name}"

    def matches_query(self, query: str) -> bool:
        """Check if this hallmark matches a search query."""
        query_lower = query.lower()
        return (
            query_lower in self.id.lower()
            or query_lower in self.name.lower()
            or query_lower in self.description.lower()
            or any(query_lower in kw.lower() for kw in self.keywords)
        )


# =============================================================================
# HALLMARK GENE DEFINITIONS
# =============================================================================

# --- Capsid Proteins (Community Structure) ---

MCP_HK97 = HallmarkGene(
    id="MCP_HK97",
    name="Major Capsid Protein (HK97-fold)",
    description="Major capsid protein with HK97-fold, present in most tailed phages (Caudoviricetes). The most conserved structural protein.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["major capsid", "capsid protein", "HK97", "head protein", "coat protein"],
    priority=1,
)

MCP_CRASS = HallmarkGene(
    id="MCP_crAss",
    name="Major Capsid Protein (crAss-like)",
    description="crAss-specific major capsid protein. Diagnostic for crAss-like phages, the most abundant phages in human gut.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CRASS_LIKE],
    keywords=["crass", "crassphage", "crass-like", "capsid"],
    priority=1,
)

MCP_MICROVIRIDAE = HallmarkGene(
    id="MCP_Microviridae",
    name="Major Capsid Protein VP1 (Microviridae)",
    description="VP1-like major capsid and pilot protein of Microviridae (small ssDNA phages).",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.MICROVIRIDAE],
    keywords=["VP1", "microviridae", "pilot protein", "ssDNA", "capsid F"],
    priority=1,
)

PORTAL = HallmarkGene(
    id="Portal",
    name="Portal Protein",
    description="Portal protein forms the DNA entry/exit channel in the capsid. Highly conserved in tailed phages.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES, PhageGroup.CRASS_LIKE],
    keywords=["portal", "head-tail connector", "DNA entry"],
    priority=2,
)

# --- Terminases (Phylogenetic Diversity) ---

TERL = HallmarkGene(
    id="TerL",
    name="Terminase Large Subunit",
    description="Large terminase subunit - DNA packaging ATPase motor. Universal phylogenetic marker for tailed phages.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES, PhageGroup.CRASS_LIKE],
    keywords=["terminase", "terminase large", "TerL", "DNA packaging", "packaging ATPase"],
    priority=1,
)

TERS = HallmarkGene(
    id="TerS",
    name="Terminase Small Subunit",
    description="Small terminase subunit - DNA recognition for packaging. More variable than TerL.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["terminase small", "TerS", "DNA recognition"],
    priority=2,
)

# --- Tail Proteins ---

TAIL_FIBER = HallmarkGene(
    id="TailFiber",
    name="Tail Fiber Protein",
    description="Tail fiber proteins mediate host recognition. Highly variable, indicates host range.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["tail fiber", "receptor binding", "host recognition", "tail spike"],
    priority=2,
)

BASEPLATE = HallmarkGene(
    id="Baseplate",
    name="Baseplate Protein",
    description="Baseplate structural proteins at the tail tip.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["baseplate", "tail tip", "wedge"],
    priority=3,
)

# --- Lysogeny Markers (Temperate vs Lytic Balance) ---

INT_TYR = HallmarkGene(
    id="Int_Tyr",
    name="Tyrosine Integrase",
    description="Tyrosine recombinase integrase - most common integrase type. Indicates temperate phage capacity.",
    category=EcologicalCategory.LYSOGENY,
    target_groups=[PhageGroup.UNIVERSAL],
    keywords=["integrase", "tyrosine recombinase", "site-specific recombinase", "lysogeny"],
    priority=1,
)

INT_SER = HallmarkGene(
    id="Int_Ser",
    name="Serine Integrase",
    description="Serine recombinase integrase - alternative integrase mechanism.",
    category=EcologicalCategory.LYSOGENY,
    target_groups=[PhageGroup.UNIVERSAL],
    keywords=["serine recombinase", "resolvase", "invertase"],
    priority=1,
)

EXCISIONASE = HallmarkGene(
    id="Excisionase",
    name="Excisionase",
    description="Excisionase directs prophage excision. Indicates lysogenic state regulation.",
    category=EcologicalCategory.LYSOGENY,
    target_groups=[PhageGroup.UNIVERSAL],
    keywords=["excisionase", "xis", "excision"],
    priority=2,
)

CI_REPRESSOR = HallmarkGene(
    id="CI_Repressor",
    name="CI-like Repressor",
    description="CI-like transcriptional repressor maintains lysogeny.",
    category=EcologicalCategory.LYSOGENY,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["CI repressor", "lysogenic repressor", "immunity repressor"],
    priority=2,
)

# --- Lysis Genes (Active Infection) ---

HOLIN = HallmarkGene(
    id="Holin",
    name="Holin",
    description="Holin membrane protein controls lysis timing. Marker for active lytic cycle.",
    category=EcologicalCategory.LYSIS,
    target_groups=[PhageGroup.CAUDOVIRICETES, PhageGroup.CRASS_LIKE],
    keywords=["holin", "lysis timing", "membrane protein", "pinholin"],
    priority=1,
)

ENDOLYSIN = HallmarkGene(
    id="Endolysin",
    name="Endolysin",
    description="Endolysin (peptidoglycan hydrolase) degrades cell wall. Direct marker of phage predation.",
    category=EcologicalCategory.LYSIS,
    target_groups=[PhageGroup.CAUDOVIRICETES, PhageGroup.CRASS_LIKE],
    keywords=["endolysin", "lysin", "peptidoglycan hydrolase", "muramidase", "lysozyme"],
    priority=1,
)

SPANIN = HallmarkGene(
    id="Spanin",
    name="Spanin",
    description="Spanin disrupts outer membrane in Gram-negative hosts. Part of lysis cassette.",
    category=EcologicalCategory.LYSIS,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["spanin", "Rz", "outer membrane lysis", "i-spanin", "o-spanin"],
    priority=2,
)

# --- crAss-specific Markers ---

CRASS_RNAP = HallmarkGene(
    id="crAss_RNAP",
    name="crAss-like RNA Polymerase",
    description="Unique RNA polymerase found only in crAss-like phages. Highly diagnostic marker.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.CRASS_LIKE],
    keywords=["crass RNA polymerase", "crass RNAP", "RNA polymerase"],
    priority=1,
    notes="Unique to crAss-like phages - highly specific marker",
)

CRASS_POLB = HallmarkGene(
    id="crAss_PolB",
    name="crAss-like DNA Polymerase B",
    description="PolB-type DNA polymerase characteristic of crAss-like phages.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.CRASS_LIKE],
    keywords=["DNA polymerase B", "PolB", "crass polymerase"],
    priority=2,
)

# --- Microviridae Markers ---

MICRO_GPA = HallmarkGene(
    id="Micro_gpA",
    name="Microviridae gpA (Replication Initiator)",
    description="gpA replication initiation protein of Microviridae. Rolling circle replication.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.MICROVIRIDAE],
    keywords=["gpA", "replication initiation", "rolling circle", "rep protein"],
    priority=1,
)

MICRO_GPJ = HallmarkGene(
    id="Micro_gpJ",
    name="Microviridae gpJ (DNA Pilot)",
    description="gpJ DNA pilot protein of Microviridae.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.MICROVIRIDAE],
    keywords=["gpJ", "pilot protein", "DNA pilot"],
    priority=2,
)

# --- Inoviridae (Filamentous) Markers ---

INO_PI = HallmarkGene(
    id="Ino_pI",
    name="Inoviridae pI (Assembly ATPase)",
    description="pI/pXI assembly ATPase of filamentous phages (Inoviridae).",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.INOVIRIDAE],
    keywords=["pI", "assembly ATPase", "filamentous", "inovirus"],
    priority=1,
)

INO_PVIII = HallmarkGene(
    id="Ino_pVIII",
    name="Inoviridae pVIII (Major Coat)",
    description="pVIII major coat protein of filamentous phages.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.INOVIRIDAE],
    keywords=["pVIII", "major coat", "coat protein", "filamentous coat"],
    priority=1,
)

INO_PIV = HallmarkGene(
    id="Ino_pIV",
    name="Inoviridae pIV (Secretin)",
    description="pIV secretin for phage secretion through outer membrane.",
    category=EcologicalCategory.GROUP_SPECIFIC,
    target_groups=[PhageGroup.INOVIRIDAE],
    keywords=["pIV", "secretin", "outer membrane channel"],
    priority=2,
)

# --- DNA/RNA Metabolism Markers ---

DNA_POL = HallmarkGene(
    id="DNA_Pol",
    name="DNA Polymerase",
    description="Phage-encoded DNA polymerase. Various types across phage groups.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["DNA polymerase", "replicase", "polymerase"],
    priority=2,
)

HELICASE = HallmarkGene(
    id="Helicase",
    name="Replicative Helicase",
    description="Helicase for DNA unwinding during replication.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["helicase", "DnaB", "replicative helicase"],
    priority=3,
)

PRIMASE = HallmarkGene(
    id="Primase",
    name="Primase",
    description="Primase for primer synthesis during replication.",
    category=EcologicalCategory.STRUCTURE,
    target_groups=[PhageGroup.CAUDOVIRICETES],
    keywords=["primase", "DnaG", "primer synthesis"],
    priority=3,
)


# =============================================================================
# HALLMARK PANEL
# =============================================================================

# All hallmark genes in priority order
ALL_HALLMARKS: list[HallmarkGene] = [
    # Priority 1 - Essential (Core panel ~20 genes)
    MCP_HK97,
    MCP_CRASS,
    MCP_MICROVIRIDAE,
    TERL,
    INT_TYR,
    INT_SER,
    HOLIN,
    ENDOLYSIN,
    CRASS_RNAP,
    MICRO_GPA,
    INO_PI,
    INO_PVIII,
    # Priority 2 - Important (Extended panel ~30 genes)
    PORTAL,
    TERS,
    TAIL_FIBER,
    EXCISIONASE,
    CI_REPRESSOR,
    SPANIN,
    CRASS_POLB,
    MICRO_GPJ,
    INO_PIV,
    DNA_POL,
    # Priority 3 - Supplementary (Full panel ~36 genes)
    BASEPLATE,
    HELICASE,
    PRIMASE,
]

# Lookup by ID
HALLMARK_BY_ID: dict[str, HallmarkGene] = {h.id: h for h in ALL_HALLMARKS}


def get_hallmark(hallmark_id: str) -> HallmarkGene | None:
    """Get a hallmark gene by ID."""
    return HALLMARK_BY_ID.get(hallmark_id)


def get_hallmarks_by_category(category: EcologicalCategory) -> list[HallmarkGene]:
    """Get all hallmarks in a category."""
    return [h for h in ALL_HALLMARKS if h.category == category]


def get_hallmarks_by_group(group: PhageGroup) -> list[HallmarkGene]:
    """Get all hallmarks targeting a phage group."""
    return [h for h in ALL_HALLMARKS if group in h.target_groups]


def get_hallmarks_by_priority(max_priority: int = 1) -> list[HallmarkGene]:
    """Get hallmarks up to a given priority level."""
    return [h for h in ALL_HALLMARKS if h.priority <= max_priority]


def get_core_panel() -> list[HallmarkGene]:
    """Get the core panel (priority 1 genes, ~12 genes)."""
    return get_hallmarks_by_priority(1)


def get_extended_panel() -> list[HallmarkGene]:
    """Get the extended panel (priority 1-2 genes, ~22 genes)."""
    return get_hallmarks_by_priority(2)


def get_full_panel() -> list[HallmarkGene]:
    """Get the full panel (all ~25 genes)."""
    return ALL_HALLMARKS.copy()

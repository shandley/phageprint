"""Configuration constants for database module."""

from enum import Enum
from pathlib import Path


# Default data directory
DEFAULT_DATA_DIR = Path.home() / ".phageprint" / "data"


class FunctionalCategory(str, Enum):
    """Standardized functional categories for phage genes.

    These categories are used to normalize annotations across databases
    and to identify hallmark genes for ecological fingerprinting.
    """

    # Structural proteins
    HEAD_PACKAGING = "head and packaging"
    CONNECTOR = "connector"
    TAIL = "tail"

    # DNA/RNA related
    DNA_REPLICATION = "DNA, RNA and nucleotide metabolism"
    TRANSCRIPTION = "transcription regulation"

    # Integration and excision
    INTEGRATION = "integration and excision"

    # Lysis
    LYSIS = "lysis"

    # Moron and auxiliary
    MORON = "moron, auxiliary metabolic gene and host takeover"

    # Other/unknown
    OTHER = "other"
    UNKNOWN = "unknown function"


# PHROGs configuration
PHROGS_CONFIG = {
    "base_url": "https://phrogs.lmge.uca.fr/",
    "annotation_url": "https://phrogs.lmge.uca.fr/downloads_from_website/phrog_annot_v4.tsv",
    "hmm_url": "https://phrogs.lmge.uca.fr/downloads_from_website/HMM_phrog.tar.gz",
    "fasta_url": "https://phrogs.lmge.uca.fr/downloads_from_website/FAA_phrog.tar.gz",
    "verify_ssl": False,  # SSL certificate expired
    "version": "v4",
    "local_dir": "phrogs",
    "annotation_file": "phrog_annot_v4.tsv",
    "hmm_dir": "HMM_phrog",
    "fasta_file": "FAA_phrog.tar.gz",
}

# pVOGs configuration
PVOGS_CONFIG = {
    "ftp_base": "ftp://ftp.ncbi.nlm.nih.gov/pub/kristensen/pVOGs/",
    "vog_table_url": "ftp://ftp.ncbi.nlm.nih.gov/pub/kristensen/pVOGs/downloads/VOGTable.txt",
    "species_table_url": "ftp://ftp.ncbi.nlm.nih.gov/pub/kristensen/pVOGs/downloads/SpeciesTable.txt",
    "fasta_url": "ftp://ftp.ncbi.nlm.nih.gov/pub/kristensen/pVOGs/downloads/AllvogHMMprofiles.tar.gz",
    "version": "2016",  # Last update
    "local_dir": "pvogs",
    "vog_table_file": "VOGTable.txt",
    "species_table_file": "SpeciesTable.txt",
}

# INPHARED configuration
INPHARED_CONFIG = {
    "s3_bucket": "https://millardlab-inphared.s3.climb.ac.uk/",
    "github_url": "https://github.com/RyanCook94/inphared",
    "local_dir": "inphared",
    "data_file_pattern": "{date}_data.tsv",
    "vfam_file_pattern": "{date}_vConTACT2_proteins.faa",
}

# Valid database names
VALID_DATABASES = ["phrogs", "pvogs", "inphared"]


# Category mapping from PHROGs categories
PHROGS_CATEGORY_MAP = {
    "head and packaging": FunctionalCategory.HEAD_PACKAGING,
    "connector": FunctionalCategory.CONNECTOR,
    "tail": FunctionalCategory.TAIL,
    "DNA, RNA and nucleotide metabolism": FunctionalCategory.DNA_REPLICATION,
    "transcription regulation": FunctionalCategory.TRANSCRIPTION,
    "integration and excision": FunctionalCategory.INTEGRATION,
    "lysis": FunctionalCategory.LYSIS,
    "moron, auxiliary metabolic gene and host takeover": FunctionalCategory.MORON,
    "other": FunctionalCategory.OTHER,
    "unknown function": FunctionalCategory.UNKNOWN,
}


# Hallmark gene indicators - keywords that suggest hallmark genes
HALLMARK_KEYWORDS = {
    FunctionalCategory.HEAD_PACKAGING: [
        "major capsid",
        "capsid protein",
        "terminase large",
        "terminase",
        "portal",
        "head",
        "prohead",
    ],
    FunctionalCategory.TAIL: [
        "tail fiber",
        "tail spike",
        "baseplate",
        "tail tube",
        "tail sheath",
    ],
    FunctionalCategory.INTEGRATION: [
        "integrase",
        "recombinase",
        "excisionase",
        "site-specific recombinase",
    ],
    FunctionalCategory.LYSIS: [
        "holin",
        "endolysin",
        "lysin",
        "spanin",
        "lysis",
    ],
    FunctionalCategory.DNA_REPLICATION: [
        "polymerase",
        "helicase",
        "primase",
        "dna polymerase",
        "rna polymerase",
    ],
}

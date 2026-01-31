"""Data models for the databases module."""

from dataclasses import dataclass, field
from datetime import datetime
from pathlib import Path

from .config import FunctionalCategory


@dataclass
class ProteinFamily:
    """Represents a phage protein family from any database.

    Attributes:
        family_id: Unique identifier (e.g., "phrog_1", "VOG00001")
        source: Source database ("phrogs", "pvogs", "inphared")
        name: Human-readable name or annotation
        function: Functional description
        category: Standardized functional category
        member_count: Number of protein members in the family
        phage_count: Number of distinct phages with this family
        color: Display color (from PHROGs)
        annot_type: Annotation type or confidence level
    """

    family_id: str
    source: str
    name: str
    function: str
    category: FunctionalCategory
    member_count: int = 0
    phage_count: int = 0
    color: str = ""
    annot_type: str = ""

    def __str__(self) -> str:
        return f"{self.family_id}: {self.name} ({self.category.value})"

    def matches_query(self, query: str) -> bool:
        """Check if this family matches a search query."""
        query_lower = query.lower()
        return (
            query_lower in self.family_id.lower()
            or query_lower in self.name.lower()
            or query_lower in self.function.lower()
        )

    def is_hallmark_candidate(self) -> bool:
        """Check if this family is likely a hallmark gene."""
        from .config import HALLMARK_KEYWORDS

        keywords = HALLMARK_KEYWORDS.get(self.category, [])
        name_lower = self.name.lower()
        func_lower = self.function.lower()

        for keyword in keywords:
            if keyword in name_lower or keyword in func_lower:
                return True
        return False


@dataclass
class DatabaseMetadata:
    """Metadata about a downloaded database.

    Attributes:
        database: Database name ("phrogs", "pvogs", "inphared")
        version: Version string
        download_timestamp: When the database was downloaded
        file_path: Path to the main data file
        file_size_bytes: Size of the main data file
        family_count: Number of protein families
        additional_files: Dict of additional downloaded files
    """

    database: str
    version: str
    download_timestamp: datetime
    file_path: Path
    file_size_bytes: int
    family_count: int = 0
    additional_files: dict[str, Path] = field(default_factory=dict)

    def to_dict(self) -> dict:
        """Convert to dictionary for JSON serialization."""
        return {
            "database": self.database,
            "version": self.version,
            "download_timestamp": self.download_timestamp.isoformat(),
            "file_path": str(self.file_path),
            "file_size_bytes": self.file_size_bytes,
            "family_count": self.family_count,
            "additional_files": {k: str(v) for k, v in self.additional_files.items()},
        }

    @classmethod
    def from_dict(cls, data: dict) -> "DatabaseMetadata":
        """Create from dictionary (JSON deserialization)."""
        return cls(
            database=data["database"],
            version=data["version"],
            download_timestamp=datetime.fromisoformat(data["download_timestamp"]),
            file_path=Path(data["file_path"]),
            file_size_bytes=data["file_size_bytes"],
            family_count=data.get("family_count", 0),
            additional_files={k: Path(v) for k, v in data.get("additional_files", {}).items()},
        )


@dataclass
class SearchResult:
    """A search result from querying databases.

    Attributes:
        family: The matched protein family
        score: Relevance score (higher is better)
        match_field: Which field matched (id, name, function)
    """

    family: ProteinFamily
    score: float
    match_field: str

    def __str__(self) -> str:
        return f"{self.family.family_id} ({self.match_field}, score={self.score:.2f})"


@dataclass
class PhageGenome:
    """Represents a phage genome from INPHARED.

    Attributes:
        accession: GenBank accession number
        name: Phage name
        taxonomy: Taxonomic classification
        host: Host organism
        genome_length: Length in base pairs
        proteins: Number of predicted proteins
        gc_content: GC percentage
        isolation_source: Where the phage was isolated
    """

    accession: str
    name: str
    taxonomy: str = ""
    host: str = ""
    genome_length: int = 0
    proteins: int = 0
    gc_content: float = 0.0
    isolation_source: str = ""

    def __str__(self) -> str:
        return f"{self.accession}: {self.name}"


@dataclass
class VOGInfo:
    """Represents a pVOG orthologous group.

    Attributes:
        vog_id: VOG identifier (e.g., "VOG00001")
        description: Functional description
        protein_count: Number of proteins in the VOG
        species_count: Number of species with this VOG
        category: Functional category
        consensus_function: Consensus functional annotation
    """

    vog_id: str
    description: str
    protein_count: int = 0
    species_count: int = 0
    category: FunctionalCategory = FunctionalCategory.UNKNOWN
    consensus_function: str = ""

    def to_protein_family(self) -> ProteinFamily:
        """Convert to a ProteinFamily for unified interface."""
        return ProteinFamily(
            family_id=self.vog_id,
            source="pvogs",
            name=self.description,
            function=self.consensus_function or self.description,
            category=self.category,
            member_count=self.protein_count,
            phage_count=self.species_count,
        )


@dataclass
class DownloadProgress:
    """Tracks download progress.

    Attributes:
        url: URL being downloaded
        file_name: Local file name
        total_bytes: Total size (if known)
        downloaded_bytes: Bytes downloaded so far
        status: Current status (downloading, complete, failed)
    """

    url: str
    file_name: str
    total_bytes: int = 0
    downloaded_bytes: int = 0
    status: str = "pending"

    @property
    def progress_percent(self) -> float:
        """Get download progress as percentage."""
        if self.total_bytes == 0:
            return 0.0
        return (self.downloaded_bytes / self.total_bytes) * 100

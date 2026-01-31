"""pVOGs database integration.

pVOGs (Prokaryotic Virus Orthologous Groups) is a database of protein
orthologous groups from prokaryotic viruses.

Website: http://dmk-brain.ecn.uiowa.edu/pVOGs/
Data: ftp://ftp.ncbi.nlm.nih.gov/pub/kristensen/pVOGs/

Note: pVOGs was last updated in 2016 but remains a valuable resource
for phage protein classification.
"""

import csv
import urllib.request
from datetime import datetime
from pathlib import Path

from .base import DatabaseBackend
from .config import PVOGS_CONFIG, FunctionalCategory
from .exceptions import DatabaseNotFoundError, DownloadError, ParseError
from .models import DatabaseMetadata, ProteinFamily, VOGInfo


class pVOGsBackend(DatabaseBackend):
    """Backend for the pVOGs database."""

    name = "pvogs"
    version = PVOGS_CONFIG["version"]

    def __init__(self, data_dir: Path | None = None):
        super().__init__(data_dir)
        self._vog_info: dict[str, VOGInfo] = {}
        self._species_count: dict[str, int] = {}

    @property
    def vog_table_path(self) -> Path:
        """Path to the VOG table file."""
        return self.local_dir / PVOGS_CONFIG["vog_table_file"]

    @property
    def species_table_path(self) -> Path:
        """Path to the species table file."""
        return self.local_dir / PVOGS_CONFIG["species_table_file"]

    def is_available(self) -> bool:
        """Check if pVOGs is downloaded."""
        return self.vog_table_path.exists()

    def fetch(
        self,
        force: bool = False,
        include_hmm: bool = False,
        include_sequences: bool = False,
    ) -> DatabaseMetadata:
        """Download pVOGs database files.

        Args:
            force: Re-download even if files exist
            include_hmm: Download HMM profiles (large, ~1GB)
            include_sequences: Not applicable for pVOGs

        Returns:
            DatabaseMetadata with download information
        """
        self.local_dir.mkdir(parents=True, exist_ok=True)

        additional_files: dict[str, Path] = {}

        # Download VOG table
        if force or not self.vog_table_path.exists():
            self._download_ftp_file(
                PVOGS_CONFIG["vog_table_url"],
                self.vog_table_path,
            )

        # Download species table
        if force or not self.species_table_path.exists():
            self._download_ftp_file(
                PVOGS_CONFIG["species_table_url"],
                self.species_table_path,
            )
            additional_files["species_table"] = self.species_table_path

        # Load to get family count
        self.load()

        self._metadata = DatabaseMetadata(
            database=self.name,
            version=self.version,
            download_timestamp=datetime.now(),
            file_path=self.vog_table_path,
            file_size_bytes=self.vog_table_path.stat().st_size,
            family_count=len(self._families) if self._families else 0,
            additional_files=additional_files,
        )

        return self._metadata

    def _download_ftp_file(self, url: str, dest: Path) -> None:
        """Download a file from FTP.

        Args:
            url: FTP URL to download from
            dest: Destination path
        """
        try:
            urllib.request.urlretrieve(url, dest)
        except Exception as e:
            raise DownloadError(url, str(e))

    def load(self) -> None:
        """Load pVOGs data from the table files."""
        if not self.is_available():
            raise DatabaseNotFoundError(self.name)

        self._families = []
        self._vog_info = {}

        # First, load species counts if available
        if self.species_table_path.exists():
            self._load_species_table()

        # Then load VOG table
        self._load_vog_table()

    def _load_species_table(self) -> None:
        """Load species counts from SpeciesTable.txt."""
        try:
            with open(self.species_table_path, "r", encoding="utf-8") as f:
                reader = csv.reader(f, delimiter="\t")
                # Skip header
                next(reader, None)
                for row in reader:
                    if len(row) >= 2:
                        vog_id = row[0].strip()
                        # Count species entries
                        self._species_count[vog_id] = self._species_count.get(vog_id, 0) + 1
        except (OSError, csv.Error) as e:
            # Non-fatal - continue without species counts
            pass

    def _load_vog_table(self) -> None:
        """Load VOG annotations from VOGTable.txt.

        VOGTable format:
        Column 0: pVOGs (VOG ID)
        Column 1: Host Domain
        Column 2: Number of Sequences
        Column 3: Number of Genomes
        Column 4: Number of Virus Families
        Column 5: Number of Virus Genera
        Column 6: Protein Annotations (semicolon-separated)
        Column 7: Mapping to POGs 2013
        """
        try:
            with open(self.vog_table_path, "r", encoding="utf-8") as f:
                reader = csv.reader(f, delimiter="\t")
                # Skip header line
                header = next(reader, None)

                for row in reader:
                    if len(row) < 7:
                        continue

                    vog_id = row[0].strip()
                    protein_count = self._safe_int(row[2])  # Number of Sequences
                    species_count = self._safe_int(row[3])  # Number of Genomes
                    # Protein annotations are semicolon-separated in column 6
                    annotations = row[6].strip() if len(row) > 6 else ""
                    # Get first meaningful annotation (skip "-")
                    annot_list = [a.strip() for a in annotations.split(";") if a.strip() and a.strip() != "-"]
                    description = annot_list[0] if annot_list else "hypothetical protein"

                    # Map category based on description
                    category = self._map_category("", description)

                    vog_info = VOGInfo(
                        vog_id=vog_id,
                        description=description,
                        protein_count=protein_count,
                        species_count=species_count,
                        category=category,
                        consensus_function=annotations,  # Store full annotations
                    )

                    self._vog_info[vog_id] = vog_info
                    self._families.append(vog_info.to_protein_family())

        except (OSError, csv.Error) as e:
            raise ParseError(str(self.vog_table_path), str(e))

    def _safe_int(self, value: str) -> int:
        """Safely convert a string to int."""
        try:
            return int(value.strip())
        except (ValueError, AttributeError):
            return 0

    def _map_category(self, func_code: str, description: str) -> FunctionalCategory:
        """Map pVOGs functional code to our category.

        pVOGs uses codes like Xh, Xp, Xr, etc.
        - Xh: Hypothetical
        - Xp: Predicted function
        - Xr: Known function
        """
        desc_lower = description.lower()

        # Try to infer category from description
        if any(kw in desc_lower for kw in ["capsid", "head", "portal", "terminase"]):
            return FunctionalCategory.HEAD_PACKAGING
        if any(kw in desc_lower for kw in ["tail", "baseplate", "fiber"]):
            return FunctionalCategory.TAIL
        if any(kw in desc_lower for kw in ["integrase", "recombinase", "excision"]):
            return FunctionalCategory.INTEGRATION
        if any(kw in desc_lower for kw in ["lysin", "holin", "lysis"]):
            return FunctionalCategory.LYSIS
        if any(kw in desc_lower for kw in ["polymerase", "helicase", "primase", "dna", "rna"]):
            return FunctionalCategory.DNA_REPLICATION
        if any(kw in desc_lower for kw in ["transcription", "regulator"]):
            return FunctionalCategory.TRANSCRIPTION

        # Check function code
        if func_code.startswith("Xh"):
            return FunctionalCategory.UNKNOWN

        return FunctionalCategory.OTHER

    def get_families(self) -> list[ProteinFamily]:
        """Get all VOG families as ProteinFamily objects."""
        if self._families is None:
            self.load()
        return self._families or []

    def get_vog(self, vog_id: str) -> VOGInfo | None:
        """Get VOG information by ID.

        Args:
            vog_id: VOG identifier (e.g., "VOG00001")

        Returns:
            VOGInfo or None if not found
        """
        if not self._vog_info:
            self.load()
        return self._vog_info.get(vog_id)


def get_pvogs(data_dir: Path | None = None) -> pVOGsBackend:
    """Get a pVOGs backend instance.

    Args:
        data_dir: Optional custom data directory

    Returns:
        pVOGsBackend instance
    """
    return pVOGsBackend(data_dir)

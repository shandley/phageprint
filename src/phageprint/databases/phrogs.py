"""PHROGs database integration.

PHROGs (Prokaryotic Virus Remote Homologous Groups) is a curated database
of phage protein families with functional annotations.

Website: https://phrogs.lmge.uca.fr/

Note: The PHROGs website has an expired SSL certificate, so we use
verify=False for downloads.
"""

import csv
import tarfile
from datetime import datetime
from pathlib import Path

import requests

from .base import DatabaseBackend
from .config import PHROGS_CATEGORY_MAP, PHROGS_CONFIG, FunctionalCategory
from .exceptions import DatabaseNotFoundError, DownloadError, ParseError
from .models import DatabaseMetadata, ProteinFamily


class PHROGsBackend(DatabaseBackend):
    """Backend for the PHROGs database."""

    name = "phrogs"
    version = PHROGS_CONFIG["version"]

    def __init__(self, data_dir: Path | None = None):
        super().__init__(data_dir)
        self._annotation_path: Path | None = None

    @property
    def annotation_path(self) -> Path:
        """Path to the annotation TSV file."""
        return self.local_dir / PHROGS_CONFIG["annotation_file"]

    @property
    def hmm_dir(self) -> Path:
        """Path to the HMM profiles directory."""
        return self.local_dir / PHROGS_CONFIG["hmm_dir"]

    @property
    def fasta_path(self) -> Path:
        """Path to the representative sequences FASTA."""
        return self.local_dir / PHROGS_CONFIG["fasta_file"]

    def is_available(self) -> bool:
        """Check if PHROGs is downloaded."""
        return self.annotation_path.exists()

    def fetch(
        self,
        force: bool = False,
        include_hmm: bool = False,
        include_sequences: bool = False,
    ) -> DatabaseMetadata:
        """Download PHROGs database files.

        Args:
            force: Re-download even if files exist
            include_hmm: Download HMM profiles (~270 MB compressed)
            include_sequences: Download representative sequences (~13 MB)

        Returns:
            DatabaseMetadata with download information
        """
        # Create local directory
        self.local_dir.mkdir(parents=True, exist_ok=True)

        additional_files: dict[str, Path] = {}

        # Download annotation file
        if force or not self.annotation_path.exists():
            self._download_file(
                PHROGS_CONFIG["annotation_url"],
                self.annotation_path,
            )

        # Optionally download HMM profiles
        if include_hmm and (force or not self.hmm_dir.exists()):
            hmm_tar = self.local_dir / "HMM_phrog_v4.tar.gz"
            self._download_file(PHROGS_CONFIG["hmm_url"], hmm_tar)
            self._extract_tar(hmm_tar, self.local_dir)
            additional_files["hmm"] = self.hmm_dir

        # Optionally download sequences
        if include_sequences and (force or not self.fasta_path.exists()):
            self._download_file(PHROGS_CONFIG["fasta_url"], self.fasta_path)
            additional_files["fasta"] = self.fasta_path

        # Load to get family count
        self.load()

        # Create metadata
        self._metadata = DatabaseMetadata(
            database=self.name,
            version=self.version,
            download_timestamp=datetime.now(),
            file_path=self.annotation_path,
            file_size_bytes=self.annotation_path.stat().st_size,
            family_count=len(self._families) if self._families else 0,
            additional_files=additional_files,
        )

        return self._metadata

    def _download_file(self, url: str, dest: Path) -> None:
        """Download a file with progress tracking.

        Args:
            url: URL to download from
            dest: Destination path
        """
        try:
            # PHROGs has expired SSL cert
            response = requests.get(
                url,
                stream=True,
                verify=PHROGS_CONFIG["verify_ssl"],
                timeout=60,
            )
            response.raise_for_status()

            total_size = int(response.headers.get("content-length", 0))

            with open(dest, "wb") as f:
                downloaded = 0
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)
                    downloaded += len(chunk)

        except requests.RequestException as e:
            raise DownloadError(url, str(e))

    def _extract_tar(self, tar_path: Path, dest_dir: Path) -> None:
        """Extract a tar.gz file.

        Args:
            tar_path: Path to the tar.gz file
            dest_dir: Directory to extract to
        """
        try:
            with tarfile.open(tar_path, "r:gz") as tar:
                tar.extractall(path=dest_dir)
        except tarfile.TarError as e:
            raise ParseError(str(tar_path), f"Failed to extract: {e}")

    def load(self) -> None:
        """Load PHROGs annotations from the TSV file."""
        if not self.is_available():
            raise DatabaseNotFoundError(self.name)

        self._families = []

        try:
            with open(self.annotation_path, "r", encoding="utf-8") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    family = self._parse_row(row)
                    if family:
                        self._families.append(family)
        except (OSError, csv.Error) as e:
            raise ParseError(str(self.annotation_path), str(e))

    def _parse_row(self, row: dict) -> ProteinFamily | None:
        """Parse a row from the annotation TSV.

        Expected columns:
        - phrog: PHROG ID number
        - annot: Functional annotation
        - category: Functional category
        - color: Display color
        """
        try:
            phrog_id = row.get("phrog", "").strip()
            if not phrog_id:
                return None

            annot = row.get("annot", "").strip()
            category_str = row.get("category", "").strip()
            color = row.get("color", "").strip()

            # Map category to enum
            category = PHROGS_CATEGORY_MAP.get(
                category_str,
                FunctionalCategory.UNKNOWN,
            )

            return ProteinFamily(
                family_id=f"phrog_{phrog_id}",
                source=self.name,
                name=annot,
                function=annot,
                category=category,
                color=color,
            )
        except (KeyError, ValueError):
            return None

    def get_families(self) -> list[ProteinFamily]:
        """Get all PHROG families."""
        if self._families is None:
            self.load()
        return self._families or []

    def get_by_color(self, color: str) -> list[ProteinFamily]:
        """Get families by display color.

        PHROGs uses colors to visually group related functions:
        - Blue: head and packaging
        - Green: DNA/RNA metabolism
        - Yellow: tail
        - etc.

        Args:
            color: Color name (e.g., "blue", "#0000FF")

        Returns:
            List of families with that color
        """
        families = self.get_families()
        return [f for f in families if color.lower() in f.color.lower()]


def get_phrogs(data_dir: Path | None = None) -> PHROGsBackend:
    """Get a PHROGs backend instance.

    Args:
        data_dir: Optional custom data directory

    Returns:
        PHROGsBackend instance
    """
    return PHROGsBackend(data_dir)

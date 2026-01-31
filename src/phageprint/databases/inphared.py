"""INPHARED database integration.

INPHARED is a comprehensive database of phage genomes with standardized
annotations and metadata.

GitHub: https://github.com/RyanCook94/inphared
Data: https://millardlab-inphared.s3.climb.ac.uk/

Note: INPHARED is genome-centric (not protein family-centric), so we
extract protein annotations from the genome data.
"""

import csv
import gzip
import re
import shutil
from datetime import datetime
from pathlib import Path

import requests

from .base import DatabaseBackend
from .config import INPHARED_CONFIG, FunctionalCategory
from .exceptions import DatabaseNotFoundError, DownloadError, ParseError
from .models import DatabaseMetadata, PhageGenome, ProteinFamily


class INPHAREDBackend(DatabaseBackend):
    """Backend for the INPHARED database."""

    name = "inphared"
    version = "latest"  # Auto-discovered

    def __init__(self, data_dir: Path | None = None):
        super().__init__(data_dir)
        self._genomes: list[PhageGenome] = []
        self._latest_date: str | None = None

    @property
    def data_path(self) -> Path:
        """Path to the main data TSV file."""
        if self._latest_date:
            return self.local_dir / f"{self._latest_date}_data.tsv"
        # Look for existing data file
        if self.local_dir.exists():
            for f in self.local_dir.glob("*_data.tsv"):
                return f
        return self.local_dir / "data.tsv"

    def is_available(self) -> bool:
        """Check if INPHARED is downloaded."""
        if self.local_dir.exists():
            for f in self.local_dir.glob("*_data.tsv"):
                return True
        return False

    def fetch(
        self,
        force: bool = False,
        include_hmm: bool = False,
        include_sequences: bool = False,
    ) -> DatabaseMetadata:
        """Download INPHARED database files.

        Args:
            force: Re-download even if files exist
            include_hmm: Not applicable for INPHARED
            include_sequences: Download protein FASTA files

        Returns:
            DatabaseMetadata with download information
        """
        self.local_dir.mkdir(parents=True, exist_ok=True)

        additional_files: dict[str, Path] = {}

        # Discover latest release
        self._latest_date = self._discover_latest_release()
        self.version = self._latest_date or "unknown"

        # Build data file path
        data_file = self.local_dir / f"{self._latest_date}_data.tsv"
        data_file_gz = self.local_dir / f"{self._latest_date}_data.tsv.gz"

        # Download data file (gzipped)
        if force or not data_file.exists():
            data_url = f"{INPHARED_CONFIG['s3_bucket']}{self._latest_date}_data.tsv.gz"
            self._download_file(data_url, data_file_gz)
            # Decompress
            self._decompress_gzip(data_file_gz, data_file)

        # Optionally download protein sequences
        if include_sequences:
            protein_file = self.local_dir / f"{self._latest_date}_vConTACT2_proteins.faa"
            protein_file_gz = self.local_dir / f"{self._latest_date}_vConTACT2_proteins.faa.gz"
            if force or not protein_file.exists():
                protein_url = (
                    f"{INPHARED_CONFIG['s3_bucket']}{self._latest_date}_vConTACT2_proteins.faa.gz"
                )
                try:
                    self._download_file(protein_url, protein_file_gz)
                    self._decompress_gzip(protein_file_gz, protein_file)
                    additional_files["proteins"] = protein_file
                except DownloadError:
                    # Protein file may not exist for all releases
                    pass

        # Load to get genome count
        self.load()

        self._metadata = DatabaseMetadata(
            database=self.name,
            version=self.version,
            download_timestamp=datetime.now(),
            file_path=data_file,
            file_size_bytes=data_file.stat().st_size,
            family_count=len(self._genomes),  # Genomes, not families
            additional_files=additional_files,
        )

        return self._metadata

    def _discover_latest_release(self) -> str:
        """Discover the latest INPHARED release date.

        INPHARED releases are named by date (e.g., "14Apr2025").
        We check the S3 bucket listing to find the latest.

        Returns:
            Date string (e.g., "14Apr2025")
        """
        try:
            # Try to fetch the bucket listing
            response = requests.get(
                INPHARED_CONFIG["s3_bucket"],
                timeout=30,
            )
            response.raise_for_status()

            # Parse dates from the listing
            # Look for patterns like "14Apr2025_data.tsv"
            pattern = r"(\d{1,2}[A-Z][a-z]{2}\d{4})_data\.tsv"
            matches = re.findall(pattern, response.text)

            if matches:
                # Sort by date and return the latest
                # Convert to sortable format
                def date_key(date_str: str) -> datetime:
                    try:
                        return datetime.strptime(date_str, "%d%b%Y")
                    except ValueError:
                        return datetime.min

                matches.sort(key=date_key, reverse=True)
                return matches[0]

        except requests.RequestException:
            pass

        # Fallback to a known recent date
        return "14Apr2025"

    def _download_file(self, url: str, dest: Path) -> None:
        """Download a file from URL.

        Args:
            url: URL to download from
            dest: Destination path
        """
        try:
            response = requests.get(url, stream=True, timeout=120)
            response.raise_for_status()

            with open(dest, "wb") as f:
                for chunk in response.iter_content(chunk_size=8192):
                    f.write(chunk)

        except requests.RequestException as e:
            raise DownloadError(url, str(e))

    def _decompress_gzip(self, src: Path, dest: Path) -> None:
        """Decompress a gzip file.

        Args:
            src: Source gzip file
            dest: Destination file
        """
        with gzip.open(src, "rb") as f_in:
            with open(dest, "wb") as f_out:
                shutil.copyfileobj(f_in, f_out)
        # Remove the compressed file
        src.unlink()

    def load(self) -> None:
        """Load INPHARED data from the TSV file."""
        if not self.is_available():
            raise DatabaseNotFoundError(self.name)

        self._families = []
        self._genomes = []

        # Find the data file
        data_file = self.data_path
        if not data_file.exists():
            raise DatabaseNotFoundError(self.name)

        # Extract version from filename
        if match := re.match(r"(\d{1,2}[A-Z][a-z]{2}\d{4})", data_file.name):
            self.version = match.group(1)

        try:
            with open(data_file, "r", encoding="utf-8") as f:
                reader = csv.DictReader(f, delimiter="\t")
                for row in reader:
                    genome = self._parse_genome_row(row)
                    if genome:
                        self._genomes.append(genome)

        except (OSError, csv.Error) as e:
            raise ParseError(str(data_file), str(e))

    def _parse_genome_row(self, row: dict) -> PhageGenome | None:
        """Parse a genome row from INPHARED data.

        Key columns:
        - Accession: GenBank accession
        - Description: Phage name/description
        - Genus/Sub-family/Family: Taxonomy
        - Host: Host organism
        - Genome_Length: Length in bp
        - molGC: GC content
        """
        try:
            accession = row.get("Accession", "").strip()
            if not accession:
                return None

            # Build taxonomy string
            genus = row.get("Genus", "").strip()
            subfamily = row.get("Sub-family", "").strip()
            family = row.get("Family", "").strip()
            taxonomy = "; ".join(filter(None, [family, subfamily, genus]))

            return PhageGenome(
                accession=accession,
                name=row.get("Description", "").strip(),
                taxonomy=taxonomy,
                host=row.get("Host", "").strip(),
                genome_length=self._safe_int(row.get("Genome_Length", "0")),
                gc_content=self._safe_float(row.get("molGC", "0")),
            )
        except (KeyError, ValueError):
            return None

    def _safe_int(self, value: str) -> int:
        """Safely convert to int."""
        try:
            return int(float(value.strip()))
        except (ValueError, AttributeError):
            return 0

    def _safe_float(self, value: str) -> float:
        """Safely convert to float."""
        try:
            return float(value.strip())
        except (ValueError, AttributeError):
            return 0.0

    def get_families(self) -> list[ProteinFamily]:
        """Get protein families (not directly applicable to INPHARED).

        INPHARED is genome-centric, not protein family-centric.
        This returns an empty list. Use get_genomes() instead.
        """
        if self._families is None:
            self.load()
        return self._families or []

    def get_genomes(self) -> list[PhageGenome]:
        """Get all phage genomes.

        Returns:
            List of PhageGenome objects
        """
        if not self._genomes:
            self.load()
        return self._genomes

    def get_genome(self, accession: str) -> PhageGenome | None:
        """Get a genome by accession.

        Args:
            accession: GenBank accession number

        Returns:
            PhageGenome or None if not found
        """
        genomes = self.get_genomes()
        for genome in genomes:
            if genome.accession == accession:
                return genome
        return None

    def search_genomes(
        self,
        query: str,
        limit: int = 20,
    ) -> list[PhageGenome]:
        """Search genomes by name, host, or taxonomy.

        Args:
            query: Search string
            limit: Maximum results

        Returns:
            List of matching PhageGenome objects
        """
        genomes = self.get_genomes()
        query_lower = query.lower()

        results = []
        for genome in genomes:
            if (
                query_lower in genome.name.lower()
                or query_lower in genome.host.lower()
                or query_lower in genome.taxonomy.lower()
                or query_lower in genome.accession.lower()
            ):
                results.append(genome)

        return results[:limit]

    def get_statistics(self) -> dict:
        """Get statistics about the INPHARED database."""
        genomes = self.get_genomes()

        # Count by taxonomy
        family_counts: dict[str, int] = {}
        for genome in genomes:
            family = genome.taxonomy.split(";")[0].strip() if genome.taxonomy else "Unknown"
            family_counts[family] = family_counts.get(family, 0) + 1

        return {
            "database": self.name,
            "version": self.version,
            "total_genomes": len(genomes),
            "by_family": dict(sorted(family_counts.items(), key=lambda x: -x[1])[:10]),
        }


def get_inphared(data_dir: Path | None = None) -> INPHAREDBackend:
    """Get an INPHARED backend instance.

    Args:
        data_dir: Optional custom data directory

    Returns:
        INPHAREDBackend instance
    """
    return INPHAREDBackend(data_dir)

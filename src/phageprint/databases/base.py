"""Abstract base class for database backends."""

from abc import ABC, abstractmethod
from pathlib import Path
from typing import Iterator

from .config import DEFAULT_DATA_DIR, FunctionalCategory
from .models import DatabaseMetadata, ProteinFamily


class DatabaseBackend(ABC):
    """Abstract base class for phage protein database backends.

    Each database (PHROGs, pVOGs, INPHARED) implements this interface
    to provide a unified API for fetching, parsing, and searching.
    """

    # Subclasses must define these
    name: str = ""
    version: str = ""

    def __init__(self, data_dir: Path | None = None):
        """Initialize the database backend.

        Args:
            data_dir: Directory for storing downloaded data.
                     Defaults to ~/.phageprint/data/
        """
        self.data_dir = data_dir or DEFAULT_DATA_DIR
        self._families: list[ProteinFamily] | None = None
        self._metadata: DatabaseMetadata | None = None

    @property
    def local_dir(self) -> Path:
        """Get the local directory for this database."""
        return self.data_dir / self.name

    @abstractmethod
    def fetch(
        self,
        force: bool = False,
        include_hmm: bool = False,
        include_sequences: bool = False,
    ) -> DatabaseMetadata:
        """Download the database files.

        Args:
            force: Re-download even if files exist
            include_hmm: Download HMM profiles (large)
            include_sequences: Download sequence files

        Returns:
            DatabaseMetadata with download information
        """
        pass

    @abstractmethod
    def is_available(self) -> bool:
        """Check if the database is downloaded and available."""
        pass

    @abstractmethod
    def load(self) -> None:
        """Load the database into memory."""
        pass

    @abstractmethod
    def get_families(self) -> list[ProteinFamily]:
        """Get all protein families from the database.

        Returns:
            List of ProteinFamily objects
        """
        pass

    def get_family(self, family_id: str) -> ProteinFamily | None:
        """Get a specific protein family by ID.

        Args:
            family_id: The family identifier

        Returns:
            ProteinFamily or None if not found
        """
        families = self.get_families()
        for family in families:
            if family.family_id == family_id:
                return family
        return None

    def search(
        self,
        query: str,
        category: FunctionalCategory | None = None,
        limit: int = 20,
    ) -> list[ProteinFamily]:
        """Search for protein families matching a query.

        Args:
            query: Search string
            category: Filter by functional category
            limit: Maximum results to return

        Returns:
            List of matching ProteinFamily objects
        """
        families = self.get_families()
        results = []

        query_lower = query.lower()

        for family in families:
            # Filter by category if specified
            if category and family.category != category:
                continue

            # Check if query matches
            if family.matches_query(query_lower):
                results.append(family)

        # Sort by relevance (exact matches first)
        def sort_key(f: ProteinFamily) -> tuple[int, str]:
            # Exact ID match gets priority
            if query_lower == f.family_id.lower():
                return (0, f.family_id)
            # Name contains query
            if query_lower in f.name.lower():
                return (1, f.name)
            # Function contains query
            return (2, f.function)

        results.sort(key=sort_key)
        return results[:limit]

    def get_by_category(self, category: FunctionalCategory) -> list[ProteinFamily]:
        """Get all families in a functional category.

        Args:
            category: The functional category to filter by

        Returns:
            List of ProteinFamily objects in that category
        """
        families = self.get_families()
        return [f for f in families if f.category == category]

    def get_hallmark_candidates(self) -> list[ProteinFamily]:
        """Get protein families that are likely hallmark genes.

        Returns:
            List of ProteinFamily objects identified as potential hallmarks
        """
        families = self.get_families()
        return [f for f in families if f.is_hallmark_candidate()]

    def iter_families(self) -> Iterator[ProteinFamily]:
        """Iterate over all protein families.

        Yields:
            ProteinFamily objects
        """
        yield from self.get_families()

    def get_metadata(self) -> DatabaseMetadata | None:
        """Get metadata about the downloaded database.

        Returns:
            DatabaseMetadata or None if not available
        """
        return self._metadata

    def get_statistics(self) -> dict:
        """Get statistics about the database.

        Returns:
            Dictionary with database statistics
        """
        families = self.get_families()

        # Count by category
        category_counts: dict[str, int] = {}
        for family in families:
            cat = family.category.value
            category_counts[cat] = category_counts.get(cat, 0) + 1

        return {
            "database": self.name,
            "version": self.version,
            "total_families": len(families),
            "by_category": category_counts,
            "hallmark_candidates": len(self.get_hallmark_candidates()),
        }

    def __len__(self) -> int:
        """Return the number of protein families."""
        return len(self.get_families())

    def __repr__(self) -> str:
        status = "loaded" if self._families is not None else "not loaded"
        return f"<{self.__class__.__name__}({self.name}, {status})>"

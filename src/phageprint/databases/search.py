"""Unified search interface across all databases.

Provides a single entry point for searching protein families across
PHROGs, pVOGs, and INPHARED databases.
"""

from pathlib import Path

from .base import DatabaseBackend
from .config import DEFAULT_DATA_DIR, FunctionalCategory, VALID_DATABASES
from .exceptions import DatabaseNotFoundError, InvalidDatabaseError
from .inphared import INPHAREDBackend
from .models import ProteinFamily, SearchResult
from .phrogs import PHROGsBackend
from .pvogs import pVOGsBackend


def get_backend(
    database: str,
    data_dir: Path | None = None,
) -> DatabaseBackend:
    """Get the appropriate backend for a database.

    Args:
        database: Database name ("phrogs", "pvogs", "inphared")
        data_dir: Optional custom data directory

    Returns:
        DatabaseBackend instance

    Raises:
        InvalidDatabaseError: If database name is not valid
    """
    if database not in VALID_DATABASES:
        raise InvalidDatabaseError(database, VALID_DATABASES)

    if database == "phrogs":
        return PHROGsBackend(data_dir)
    elif database == "pvogs":
        return pVOGsBackend(data_dir)
    elif database == "inphared":
        return INPHAREDBackend(data_dir)

    raise InvalidDatabaseError(database, VALID_DATABASES)


def get_all_backends(
    data_dir: Path | None = None,
    only_available: bool = True,
) -> dict[str, DatabaseBackend]:
    """Get all database backends.

    Args:
        data_dir: Optional custom data directory
        only_available: Only return backends for downloaded databases

    Returns:
        Dictionary mapping database name to backend
    """
    backends = {}

    for db_name in VALID_DATABASES:
        backend = get_backend(db_name, data_dir)
        if only_available and not backend.is_available():
            continue
        backends[db_name] = backend

    return backends


def search(
    query: str,
    databases: list[str] | None = None,
    category: FunctionalCategory | None = None,
    limit: int = 20,
    data_dir: Path | None = None,
) -> list[SearchResult]:
    """Search for protein families across databases.

    Args:
        query: Search string
        databases: List of databases to search (default: all available)
        category: Filter by functional category
        limit: Maximum results per database
        data_dir: Optional custom data directory

    Returns:
        List of SearchResult objects sorted by relevance
    """
    if databases is None:
        databases = VALID_DATABASES

    all_results: list[SearchResult] = []

    for db_name in databases:
        try:
            backend = get_backend(db_name, data_dir)
            if not backend.is_available():
                continue

            families = backend.search(query, category=category, limit=limit)

            for family in families:
                # Calculate relevance score
                score = _calculate_score(query, family)
                match_field = _get_match_field(query, family)

                all_results.append(SearchResult(
                    family=family,
                    score=score,
                    match_field=match_field,
                ))

        except DatabaseNotFoundError:
            continue

    # Sort by score (descending)
    all_results.sort(key=lambda r: (-r.score, r.family.family_id))

    return all_results[:limit]


def _calculate_score(query: str, family: ProteinFamily) -> float:
    """Calculate a relevance score for a search result.

    Args:
        query: Search query
        family: Matched protein family

    Returns:
        Score between 0 and 1
    """
    query_lower = query.lower()
    score = 0.0

    # Exact ID match
    if query_lower == family.family_id.lower():
        return 1.0

    # ID contains query
    if query_lower in family.family_id.lower():
        score = max(score, 0.9)

    # Exact name match
    if query_lower == family.name.lower():
        score = max(score, 0.95)

    # Name starts with query
    if family.name.lower().startswith(query_lower):
        score = max(score, 0.8)

    # Name contains query
    if query_lower in family.name.lower():
        score = max(score, 0.7)

    # Function contains query
    if query_lower in family.function.lower():
        score = max(score, 0.5)

    # Boost hallmark candidates
    if family.is_hallmark_candidate():
        score = min(score + 0.1, 1.0)

    return score


def _get_match_field(query: str, family: ProteinFamily) -> str:
    """Determine which field matched the query.

    Args:
        query: Search query
        family: Matched protein family

    Returns:
        Field name that matched
    """
    query_lower = query.lower()

    if query_lower in family.family_id.lower():
        return "id"
    if query_lower in family.name.lower():
        return "name"
    if query_lower in family.function.lower():
        return "function"

    return "unknown"


def search_hallmarks(
    databases: list[str] | None = None,
    category: FunctionalCategory | None = None,
    data_dir: Path | None = None,
) -> list[ProteinFamily]:
    """Search for potential hallmark genes across databases.

    Args:
        databases: List of databases to search (default: all available)
        category: Filter by functional category
        data_dir: Optional custom data directory

    Returns:
        List of ProteinFamily objects identified as hallmark candidates
    """
    if databases is None:
        databases = VALID_DATABASES

    all_hallmarks: list[ProteinFamily] = []

    for db_name in databases:
        try:
            backend = get_backend(db_name, data_dir)
            if not backend.is_available():
                continue

            hallmarks = backend.get_hallmark_candidates()

            # Filter by category if specified
            if category:
                hallmarks = [h for h in hallmarks if h.category == category]

            all_hallmarks.extend(hallmarks)

        except DatabaseNotFoundError:
            continue

    return all_hallmarks


def get_category_summary(
    databases: list[str] | None = None,
    data_dir: Path | None = None,
) -> dict[str, dict[str, int]]:
    """Get a summary of protein families by category across databases.

    Args:
        databases: List of databases to summarize
        data_dir: Optional custom data directory

    Returns:
        Nested dict: {database: {category: count}}
    """
    if databases is None:
        databases = VALID_DATABASES

    summary: dict[str, dict[str, int]] = {}

    for db_name in databases:
        try:
            backend = get_backend(db_name, data_dir)
            if not backend.is_available():
                continue

            stats = backend.get_statistics()
            summary[db_name] = stats.get("by_category", {})

        except DatabaseNotFoundError:
            continue

    return summary

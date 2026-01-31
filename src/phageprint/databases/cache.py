"""Database registry and version tracking.

Manages the local cache of downloaded databases, tracking versions
and download timestamps to enable updates and status reporting.
"""

import json
from datetime import datetime
from pathlib import Path

from .config import DEFAULT_DATA_DIR, VALID_DATABASES
from .models import DatabaseMetadata


REGISTRY_FILE = "registry.json"


def get_registry_path(data_dir: Path | None = None) -> Path:
    """Get the path to the registry file.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Path to registry.json
    """
    base_dir = data_dir or DEFAULT_DATA_DIR
    return base_dir / REGISTRY_FILE


def load_registry(data_dir: Path | None = None) -> dict[str, DatabaseMetadata]:
    """Load the database registry.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Dictionary mapping database name to DatabaseMetadata
    """
    registry_path = get_registry_path(data_dir)

    if not registry_path.exists():
        return {}

    try:
        with open(registry_path, "r", encoding="utf-8") as f:
            data = json.load(f)

        return {
            name: DatabaseMetadata.from_dict(meta)
            for name, meta in data.items()
        }
    except (json.JSONDecodeError, OSError, KeyError):
        return {}


def save_registry(
    registry: dict[str, DatabaseMetadata],
    data_dir: Path | None = None,
) -> None:
    """Save the database registry.

    Args:
        registry: Dictionary mapping database name to DatabaseMetadata
        data_dir: Optional custom data directory
    """
    registry_path = get_registry_path(data_dir)
    registry_path.parent.mkdir(parents=True, exist_ok=True)

    data = {name: meta.to_dict() for name, meta in registry.items()}

    with open(registry_path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2)


def register_database(
    metadata: DatabaseMetadata,
    data_dir: Path | None = None,
) -> None:
    """Register a downloaded database.

    Args:
        metadata: Metadata for the downloaded database
        data_dir: Optional custom data directory
    """
    registry = load_registry(data_dir)
    registry[metadata.database] = metadata
    save_registry(registry, data_dir)


def get_database_status(
    database: str,
    data_dir: Path | None = None,
) -> DatabaseMetadata | None:
    """Get the status of a specific database.

    Args:
        database: Database name
        data_dir: Optional custom data directory

    Returns:
        DatabaseMetadata or None if not registered
    """
    registry = load_registry(data_dir)
    return registry.get(database)


def get_all_status(data_dir: Path | None = None) -> dict[str, dict]:
    """Get status for all databases.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Dictionary with status for each database
    """
    registry = load_registry(data_dir)
    base_dir = data_dir or DEFAULT_DATA_DIR

    status = {}
    for db_name in VALID_DATABASES:
        if db_name in registry:
            meta = registry[db_name]
            status[db_name] = {
                "available": meta.file_path.exists(),
                "version": meta.version,
                "downloaded": meta.download_timestamp.isoformat(),
                "size_mb": meta.file_size_bytes / (1024 * 1024),
                "families": meta.family_count,
            }
        else:
            status[db_name] = {
                "available": False,
                "version": None,
                "downloaded": None,
                "size_mb": 0,
                "families": 0,
            }

    return status


def is_database_available(
    database: str,
    data_dir: Path | None = None,
) -> bool:
    """Check if a database is available.

    Args:
        database: Database name
        data_dir: Optional custom data directory

    Returns:
        True if the database is downloaded and registered
    """
    status = get_database_status(database, data_dir)
    if status is None:
        return False
    return status.file_path.exists()


def clear_database(
    database: str,
    data_dir: Path | None = None,
) -> bool:
    """Remove a database from the registry and delete its files.

    Args:
        database: Database name
        data_dir: Optional custom data directory

    Returns:
        True if the database was removed
    """
    import shutil

    base_dir = data_dir or DEFAULT_DATA_DIR
    db_dir = base_dir / database

    # Remove from registry
    registry = load_registry(data_dir)
    if database in registry:
        del registry[database]
        save_registry(registry, data_dir)

    # Remove files
    if db_dir.exists():
        shutil.rmtree(db_dir)
        return True

    return False


def get_cache_size(data_dir: Path | None = None) -> int:
    """Get the total size of all cached databases.

    Args:
        data_dir: Optional custom data directory

    Returns:
        Total size in bytes
    """
    base_dir = data_dir or DEFAULT_DATA_DIR

    if not base_dir.exists():
        return 0

    total_size = 0
    for item in base_dir.rglob("*"):
        if item.is_file():
            total_size += item.stat().st_size

    return total_size


def needs_update(
    database: str,
    max_age_days: int = 30,
    data_dir: Path | None = None,
) -> bool:
    """Check if a database needs to be updated.

    Args:
        database: Database name
        max_age_days: Maximum age before update is recommended
        data_dir: Optional custom data directory

    Returns:
        True if the database is older than max_age_days
    """
    status = get_database_status(database, data_dir)
    if status is None:
        return True

    age = datetime.now() - status.download_timestamp
    return age.days > max_age_days

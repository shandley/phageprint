"""Database integration for phage protein families.

Supports:
    - PHROGs (Prokaryotic Virus Remote Homologous Groups)
    - pVOGs (Prokaryotic Virus Orthologous Groups)
    - INPHARED (phage genome database)

Usage:
    >>> from phageprint.databases import get_backend, search
    >>>
    >>> # Fetch a database
    >>> phrogs = get_backend("phrogs")
    >>> phrogs.fetch()
    >>>
    >>> # Search across databases
    >>> results = search("major capsid protein")
    >>> for result in results:
    ...     print(result.family)
"""

# Exceptions
from .exceptions import (
    DatabaseError,
    DatabaseNotFoundError,
    DownloadError,
    InvalidDatabaseError,
    ParseError,
)

# Configuration
from .config import (
    DEFAULT_DATA_DIR,
    FunctionalCategory,
    VALID_DATABASES,
)

# Models
from .models import (
    DatabaseMetadata,
    DownloadProgress,
    PhageGenome,
    ProteinFamily,
    SearchResult,
    VOGInfo,
)

# Base class
from .base import DatabaseBackend

# Backends
from .phrogs import PHROGsBackend, get_phrogs
from .pvogs import pVOGsBackend, get_pvogs
from .inphared import INPHAREDBackend, get_inphared

# Cache/registry functions
from .cache import (
    get_all_status,
    get_database_status,
    is_database_available,
    load_registry,
    register_database,
    save_registry,
    clear_database,
    get_cache_size,
    needs_update,
)

# Search functions
from .search import (
    get_all_backends,
    get_backend,
    get_category_summary,
    search,
    search_hallmarks,
)


__all__ = [
    # Exceptions
    "DatabaseError",
    "DatabaseNotFoundError",
    "DownloadError",
    "InvalidDatabaseError",
    "ParseError",
    # Configuration
    "DEFAULT_DATA_DIR",
    "FunctionalCategory",
    "VALID_DATABASES",
    # Models
    "DatabaseMetadata",
    "DownloadProgress",
    "PhageGenome",
    "ProteinFamily",
    "SearchResult",
    "VOGInfo",
    # Base class
    "DatabaseBackend",
    # Backends
    "PHROGsBackend",
    "pVOGsBackend",
    "INPHAREDBackend",
    "get_phrogs",
    "get_pvogs",
    "get_inphared",
    # Cache/registry
    "get_all_status",
    "get_database_status",
    "is_database_available",
    "load_registry",
    "register_database",
    "save_registry",
    "clear_database",
    "get_cache_size",
    "needs_update",
    # Search
    "get_all_backends",
    "get_backend",
    "get_category_summary",
    "search",
    "search_hallmarks",
]

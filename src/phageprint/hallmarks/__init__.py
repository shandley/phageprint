"""Hallmark gene definitions and panel management.

This module provides tools for defining, mapping, and managing hallmark
gene panels for phage ecological fingerprinting.

Usage:
    >>> from phageprint.hallmarks import get_panel, ALL_HALLMARKS
    >>>
    >>> # Get a predefined panel
    >>> panel = get_panel("extended")
    >>> print(f"Panel has {len(panel)} hallmarks")
    >>>
    >>> # Load database mappings
    >>> panel.load_mappings()
    >>> stats = panel.get_statistics()
"""

# Definitions
from .definitions import (
    ALL_HALLMARKS,
    HALLMARK_BY_ID,
    EcologicalCategory,
    HallmarkGene,
    PhageGroup,
    get_core_panel,
    get_extended_panel,
    get_full_panel,
    get_hallmark,
    get_hallmarks_by_category,
    get_hallmarks_by_group,
    get_hallmarks_by_priority,
)

# Mapping
from .mapping import (
    HallmarkMapping,
    export_mappings_tsv,
    find_unmapped_hallmarks,
    get_mapping_summary,
    map_all_hallmarks,
    map_hallmark_to_database,
)

# Panel management
from .panel import (
    HallmarkPanel,
    PanelStatistics,
    compare_panels,
    create_category_panel,
    create_core_panel,
    create_extended_panel,
    create_full_panel,
    create_group_panel,
    get_panel,
)

__all__ = [
    # Definitions
    "ALL_HALLMARKS",
    "HALLMARK_BY_ID",
    "EcologicalCategory",
    "HallmarkGene",
    "PhageGroup",
    "get_core_panel",
    "get_extended_panel",
    "get_full_panel",
    "get_hallmark",
    "get_hallmarks_by_category",
    "get_hallmarks_by_group",
    "get_hallmarks_by_priority",
    # Mapping
    "HallmarkMapping",
    "export_mappings_tsv",
    "find_unmapped_hallmarks",
    "get_mapping_summary",
    "map_all_hallmarks",
    "map_hallmark_to_database",
    # Panel
    "HallmarkPanel",
    "PanelStatistics",
    "compare_panels",
    "create_category_panel",
    "create_core_panel",
    "create_extended_panel",
    "create_full_panel",
    "create_group_panel",
    "get_panel",
]

"""Hallmark gene panel management.

This module provides functions for creating, validating, and exporting
hallmark gene panels for phage ecological fingerprinting.
"""

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import yaml

from .definitions import (
    ALL_HALLMARKS,
    EcologicalCategory,
    HallmarkGene,
    PhageGroup,
    get_core_panel,
    get_extended_panel,
    get_full_panel,
    get_hallmarks_by_category,
    get_hallmarks_by_group,
)
from .mapping import HallmarkMapping, map_all_hallmarks


@dataclass
class PanelStatistics:
    """Statistics about a hallmark panel."""

    total_hallmarks: int
    by_category: dict[str, int]
    by_group: dict[str, int]
    by_priority: dict[int, int]
    mapped_phrogs: int = 0
    mapped_pvogs: int = 0
    coverage_estimate: float = 0.0


@dataclass
class HallmarkPanel:
    """A curated panel of hallmark genes.

    Attributes:
        name: Panel name
        description: Panel description
        hallmarks: List of hallmark genes in the panel
        version: Panel version
    """

    name: str
    description: str
    hallmarks: list[HallmarkGene]
    version: str = "1.0"
    mappings: dict[str, HallmarkMapping] = field(default_factory=dict)

    def __len__(self) -> int:
        return len(self.hallmarks)

    def get_statistics(self) -> PanelStatistics:
        """Calculate panel statistics."""
        by_category: dict[str, int] = {}
        by_group: dict[str, int] = {}
        by_priority: dict[int, int] = {}

        for h in self.hallmarks:
            # By category
            cat = h.category.value
            by_category[cat] = by_category.get(cat, 0) + 1

            # By priority
            by_priority[h.priority] = by_priority.get(h.priority, 0) + 1

            # By group
            for group in h.target_groups:
                g = group.value
                by_group[g] = by_group.get(g, 0) + 1

        # Count mappings
        mapped_phrogs = sum(len(m.phrogs) for m in self.mappings.values())
        mapped_pvogs = sum(len(m.pvogs) for m in self.mappings.values())

        return PanelStatistics(
            total_hallmarks=len(self.hallmarks),
            by_category=by_category,
            by_group=by_group,
            by_priority=by_priority,
            mapped_phrogs=mapped_phrogs,
            mapped_pvogs=mapped_pvogs,
        )

    def load_mappings(self, data_dir: Path | None = None) -> None:
        """Load database mappings for panel hallmarks."""
        all_mappings = map_all_hallmarks(data_dir)
        self.mappings = {h.id: all_mappings[h.id] for h in self.hallmarks}

    def to_dict(self) -> dict:
        """Convert panel to dictionary for serialization."""
        return {
            "name": self.name,
            "description": self.description,
            "version": self.version,
            "hallmarks": [
                {
                    "id": h.id,
                    "name": h.name,
                    "category": h.category.value,
                    "priority": h.priority,
                    "keywords": h.keywords,
                    "target_groups": [g.value for g in h.target_groups],
                }
                for h in self.hallmarks
            ],
        }

    def save_yaml(self, path: Path) -> None:
        """Save panel to YAML file."""
        with open(path, "w") as f:
            yaml.dump(self.to_dict(), f, default_flow_style=False, sort_keys=False)

    @classmethod
    def load_yaml(cls, path: Path) -> "HallmarkPanel":
        """Load panel from YAML file."""
        with open(path) as f:
            data = yaml.safe_load(f)

        # Reconstruct hallmarks (simplified - just IDs for now)
        from .definitions import HALLMARK_BY_ID

        hallmarks = []
        for h_data in data.get("hallmarks", []):
            if h_data["id"] in HALLMARK_BY_ID:
                hallmarks.append(HALLMARK_BY_ID[h_data["id"]])

        return cls(
            name=data["name"],
            description=data["description"],
            version=data.get("version", "1.0"),
            hallmarks=hallmarks,
        )


# =============================================================================
# PREDEFINED PANELS
# =============================================================================


def create_core_panel() -> HallmarkPanel:
    """Create the core hallmark panel (~12 essential genes).

    The core panel includes only the most essential hallmark genes
    that provide broad coverage of major phage ecological guilds.
    """
    return HallmarkPanel(
        name="core",
        description="Core hallmark panel with ~12 essential genes for basic phage fingerprinting",
        hallmarks=get_core_panel(),
    )


def create_extended_panel() -> HallmarkPanel:
    """Create the extended hallmark panel (~22 genes).

    The extended panel adds important secondary markers for
    improved resolution and group-specific detection.
    """
    return HallmarkPanel(
        name="extended",
        description="Extended panel with ~22 genes for improved resolution",
        hallmarks=get_extended_panel(),
    )


def create_full_panel() -> HallmarkPanel:
    """Create the full hallmark panel (~25 genes).

    The full panel includes all defined hallmark genes for
    maximum coverage and diversity assessment.
    """
    return HallmarkPanel(
        name="full",
        description="Full panel with all ~25 hallmark genes",
        hallmarks=get_full_panel(),
    )


def create_category_panel(category: EcologicalCategory) -> HallmarkPanel:
    """Create a panel focused on a specific ecological category.

    Args:
        category: The ecological category to focus on

    Returns:
        HallmarkPanel with genes from that category
    """
    hallmarks = get_hallmarks_by_category(category)
    return HallmarkPanel(
        name=f"{category.value}_focused",
        description=f"Panel focused on {category.value} markers",
        hallmarks=hallmarks,
    )


def create_group_panel(group: PhageGroup) -> HallmarkPanel:
    """Create a panel targeting a specific phage group.

    Args:
        group: The phage group to target

    Returns:
        HallmarkPanel with genes targeting that group
    """
    hallmarks = get_hallmarks_by_group(group)
    return HallmarkPanel(
        name=f"{group.value}_targeted",
        description=f"Panel targeting {group.value} phages",
        hallmarks=hallmarks,
    )


def get_panel(
    panel_type: Literal["core", "extended", "full"] = "extended",
) -> HallmarkPanel:
    """Get a predefined panel by type.

    Args:
        panel_type: Type of panel ("core", "extended", "full")

    Returns:
        The requested HallmarkPanel
    """
    panels = {
        "core": create_core_panel,
        "extended": create_extended_panel,
        "full": create_full_panel,
    }
    return panels[panel_type]()


def compare_panels(panel1: HallmarkPanel, panel2: HallmarkPanel) -> dict:
    """Compare two hallmark panels.

    Args:
        panel1: First panel
        panel2: Second panel

    Returns:
        Dictionary with comparison results
    """
    ids1 = {h.id for h in panel1.hallmarks}
    ids2 = {h.id for h in panel2.hallmarks}

    return {
        "panel1_name": panel1.name,
        "panel2_name": panel2.name,
        "panel1_size": len(panel1),
        "panel2_size": len(panel2),
        "shared": len(ids1 & ids2),
        "only_in_panel1": list(ids1 - ids2),
        "only_in_panel2": list(ids2 - ids1),
        "jaccard_similarity": len(ids1 & ids2) / len(ids1 | ids2) if ids1 | ids2 else 0,
    }

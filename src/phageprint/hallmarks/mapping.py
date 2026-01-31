"""Map database protein families to hallmark genes.

This module provides functions to automatically map PHROGs and pVOGs
protein families to the defined hallmark gene categories based on
keyword matching and functional annotations.
"""

from dataclasses import dataclass, field
from pathlib import Path

from phageprint.databases import (
    FunctionalCategory,
    ProteinFamily,
    get_backend,
    is_database_available,
)

from .definitions import (
    ALL_HALLMARKS,
    EcologicalCategory,
    HallmarkGene,
    get_hallmark,
)


@dataclass
class HallmarkMapping:
    """Mapping between a hallmark and database families.

    Attributes:
        hallmark: The hallmark gene definition
        phrogs: List of matching PHROG families
        pvogs: List of matching pVOG families
        confidence: Mapping confidence (high, medium, low)
    """

    hallmark: HallmarkGene
    phrogs: list[ProteinFamily] = field(default_factory=list)
    pvogs: list[ProteinFamily] = field(default_factory=list)
    confidence: str = "medium"

    @property
    def total_families(self) -> int:
        """Total number of mapped families."""
        return len(self.phrogs) + len(self.pvogs)

    @property
    def has_mappings(self) -> bool:
        """Check if any mappings exist."""
        return self.total_families > 0

    def summary(self) -> str:
        """Get a summary string."""
        return f"{self.hallmark.id}: {len(self.phrogs)} PHROGs, {len(self.pvogs)} pVOGs"


def _keyword_match(text: str, keywords: list[str]) -> tuple[bool, int]:
    """Check if text matches any keywords.

    Args:
        text: Text to search
        keywords: Keywords to match

    Returns:
        Tuple of (matched, score) where score is number of matching keywords
    """
    text_lower = text.lower()
    score = 0
    for keyword in keywords:
        if keyword.lower() in text_lower:
            score += 1
    return score > 0, score


def _score_family_match(family: ProteinFamily, hallmark: HallmarkGene) -> int:
    """Score how well a protein family matches a hallmark.

    Args:
        family: Database protein family
        hallmark: Hallmark gene definition

    Returns:
        Match score (0 = no match, higher = better match)
    """
    score = 0

    # Check name
    name_match, name_score = _keyword_match(family.name, hallmark.keywords)
    if name_match:
        score += name_score * 2  # Name matches weighted higher

    # Check function
    func_match, func_score = _keyword_match(family.function, hallmark.keywords)
    if func_match:
        score += func_score

    # Bonus for category alignment
    category_map = {
        EcologicalCategory.STRUCTURE: [
            FunctionalCategory.HEAD_PACKAGING,
            FunctionalCategory.TAIL,
            FunctionalCategory.CONNECTOR,
        ],
        EcologicalCategory.LYSOGENY: [FunctionalCategory.INTEGRATION],
        EcologicalCategory.LYSIS: [FunctionalCategory.LYSIS],
    }

    expected_categories = category_map.get(hallmark.category, [])
    if family.category in expected_categories:
        score += 1

    return score


def map_hallmark_to_database(
    hallmark: HallmarkGene,
    database: str = "phrogs",
    min_score: int = 1,
    max_results: int = 50,
    data_dir: Path | None = None,
) -> list[ProteinFamily]:
    """Map a hallmark to protein families in a database.

    Args:
        hallmark: Hallmark gene to map
        database: Database to search ("phrogs" or "pvogs")
        min_score: Minimum match score to include
        max_results: Maximum families to return
        data_dir: Optional data directory

    Returns:
        List of matching ProteinFamily objects
    """
    if not is_database_available(database, data_dir):
        return []

    backend = get_backend(database, data_dir)
    backend.load()

    matches: list[tuple[int, ProteinFamily]] = []

    for family in backend.get_families():
        score = _score_family_match(family, hallmark)
        if score >= min_score:
            matches.append((score, family))

    # Sort by score descending
    matches.sort(key=lambda x: -x[0])

    return [family for _, family in matches[:max_results]]


def map_all_hallmarks(
    data_dir: Path | None = None,
    min_score: int = 1,
) -> dict[str, HallmarkMapping]:
    """Map all hallmarks to database families.

    Args:
        data_dir: Optional data directory
        min_score: Minimum match score

    Returns:
        Dictionary mapping hallmark ID to HallmarkMapping
    """
    mappings: dict[str, HallmarkMapping] = {}

    for hallmark in ALL_HALLMARKS:
        mapping = HallmarkMapping(hallmark=hallmark)

        # Map to PHROGs
        if is_database_available("phrogs", data_dir):
            mapping.phrogs = map_hallmark_to_database(
                hallmark, "phrogs", min_score, data_dir=data_dir
            )

        # Map to pVOGs
        if is_database_available("pvogs", data_dir):
            mapping.pvogs = map_hallmark_to_database(
                hallmark, "pvogs", min_score, data_dir=data_dir
            )

        # Determine confidence
        if mapping.total_families >= 10:
            mapping.confidence = "high"
        elif mapping.total_families >= 3:
            mapping.confidence = "medium"
        else:
            mapping.confidence = "low"

        mappings[hallmark.id] = mapping

    return mappings


def get_mapping_summary(
    data_dir: Path | None = None,
) -> dict[str, dict]:
    """Get a summary of hallmark mappings.

    Args:
        data_dir: Optional data directory

    Returns:
        Dictionary with mapping statistics
    """
    mappings = map_all_hallmarks(data_dir)

    summary = {
        "total_hallmarks": len(ALL_HALLMARKS),
        "mapped_hallmarks": sum(1 for m in mappings.values() if m.has_mappings),
        "total_phrogs_mapped": sum(len(m.phrogs) for m in mappings.values()),
        "total_pvogs_mapped": sum(len(m.pvogs) for m in mappings.values()),
        "by_category": {},
        "by_confidence": {"high": 0, "medium": 0, "low": 0},
    }

    # Count by category
    for cat in EcologicalCategory:
        cat_hallmarks = [h for h in ALL_HALLMARKS if h.category == cat]
        cat_mapped = sum(1 for h in cat_hallmarks if mappings[h.id].has_mappings)
        summary["by_category"][cat.value] = {
            "total": len(cat_hallmarks),
            "mapped": cat_mapped,
        }

    # Count by confidence
    for mapping in mappings.values():
        if mapping.has_mappings:
            summary["by_confidence"][mapping.confidence] += 1

    return summary


def find_unmapped_hallmarks(data_dir: Path | None = None) -> list[HallmarkGene]:
    """Find hallmarks that have no database mappings.

    Args:
        data_dir: Optional data directory

    Returns:
        List of unmapped HallmarkGene objects
    """
    mappings = map_all_hallmarks(data_dir)
    return [m.hallmark for m in mappings.values() if not m.has_mappings]


def export_mappings_tsv(
    output_path: Path,
    data_dir: Path | None = None,
) -> None:
    """Export hallmark mappings to a TSV file.

    Args:
        output_path: Path to output TSV file
        data_dir: Optional data directory
    """
    mappings = map_all_hallmarks(data_dir)

    with open(output_path, "w") as f:
        # Header
        f.write("hallmark_id\thallmark_name\tcategory\tpriority\t")
        f.write("num_phrogs\tnum_pvogs\tconfidence\tphrog_ids\tpvog_ids\n")

        for hallmark in ALL_HALLMARKS:
            mapping = mappings[hallmark.id]
            phrog_ids = ",".join(p.family_id for p in mapping.phrogs[:10])
            pvog_ids = ",".join(p.family_id for p in mapping.pvogs[:10])

            f.write(f"{hallmark.id}\t{hallmark.name}\t{hallmark.category.value}\t")
            f.write(f"{hallmark.priority}\t{len(mapping.phrogs)}\t{len(mapping.pvogs)}\t")
            f.write(f"{mapping.confidence}\t{phrog_ids}\t{pvog_ids}\n")

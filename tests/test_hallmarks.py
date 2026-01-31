"""Tests for the hallmarks module."""

import tempfile
from pathlib import Path

import pytest

from phageprint.hallmarks import (
    ALL_HALLMARKS,
    HALLMARK_BY_ID,
    EcologicalCategory,
    HallmarkGene,
    HallmarkMapping,
    HallmarkPanel,
    PhageGroup,
    compare_panels,
    create_core_panel,
    create_extended_panel,
    create_full_panel,
    get_core_panel,
    get_extended_panel,
    get_full_panel,
    get_hallmark,
    get_hallmarks_by_category,
    get_hallmarks_by_group,
    get_hallmarks_by_priority,
    get_panel,
)


class TestEcologicalCategory:
    """Test ecological category enum."""

    def test_category_values(self):
        """Test that categories have expected values."""
        assert EcologicalCategory.STRUCTURE.value == "structure"
        assert EcologicalCategory.LYSOGENY.value == "lysogeny"
        assert EcologicalCategory.LYSIS.value == "lysis"
        assert EcologicalCategory.GROUP_SPECIFIC.value == "group_specific"

    def test_category_is_string_enum(self):
        """Test that categories work as strings."""
        assert isinstance(EcologicalCategory.STRUCTURE, str)


class TestPhageGroup:
    """Test phage group enum."""

    def test_group_values(self):
        """Test that groups have expected values."""
        assert PhageGroup.CAUDOVIRICETES.value == "caudoviricetes"
        assert PhageGroup.CRASS_LIKE.value == "crass_like"
        assert PhageGroup.MICROVIRIDAE.value == "microviridae"
        assert PhageGroup.INOVIRIDAE.value == "inoviridae"
        assert PhageGroup.UNIVERSAL.value == "universal"


class TestHallmarkGene:
    """Test HallmarkGene dataclass."""

    def test_hallmark_creation(self):
        """Test creating a HallmarkGene."""
        hallmark = HallmarkGene(
            id="Test_Gene",
            name="Test Gene",
            description="A test gene",
            category=EcologicalCategory.STRUCTURE,
            target_groups=[PhageGroup.CAUDOVIRICETES],
            keywords=["test", "gene"],
        )
        assert hallmark.id == "Test_Gene"
        assert hallmark.category == EcologicalCategory.STRUCTURE
        assert len(hallmark.keywords) == 2

    def test_hallmark_str(self):
        """Test HallmarkGene string representation."""
        hallmark = HallmarkGene(
            id="Test_Gene",
            name="Test Gene",
            description="A test",
            category=EcologicalCategory.STRUCTURE,
            target_groups=[PhageGroup.CAUDOVIRICETES],
            keywords=["test"],
        )
        assert "Test_Gene" in str(hallmark)
        assert "Test Gene" in str(hallmark)

    def test_matches_query(self):
        """Test query matching."""
        hallmark = HallmarkGene(
            id="TerL",
            name="Terminase Large",
            description="DNA packaging motor",
            category=EcologicalCategory.STRUCTURE,
            target_groups=[PhageGroup.CAUDOVIRICETES],
            keywords=["terminase", "packaging"],
        )
        assert hallmark.matches_query("terminase")
        assert hallmark.matches_query("TerL")
        assert hallmark.matches_query("packaging")
        assert not hallmark.matches_query("integrase")


class TestAllHallmarks:
    """Test predefined hallmark definitions."""

    def test_all_hallmarks_not_empty(self):
        """Test that ALL_HALLMARKS is defined."""
        assert len(ALL_HALLMARKS) > 0

    def test_hallmarks_have_required_fields(self):
        """Test that all hallmarks have required fields."""
        for h in ALL_HALLMARKS:
            assert h.id
            assert h.name
            assert h.description
            assert h.category in EcologicalCategory
            assert len(h.target_groups) > 0
            assert len(h.keywords) > 0
            assert h.priority in [1, 2, 3]

    def test_hallmark_ids_unique(self):
        """Test that hallmark IDs are unique."""
        ids = [h.id for h in ALL_HALLMARKS]
        assert len(ids) == len(set(ids))

    def test_hallmark_by_id_lookup(self):
        """Test HALLMARK_BY_ID dictionary."""
        assert "TerL" in HALLMARK_BY_ID
        assert "MCP_HK97" in HALLMARK_BY_ID
        assert HALLMARK_BY_ID["TerL"].name == "Terminase Large Subunit"


class TestGetHallmark:
    """Test get_hallmark function."""

    def test_get_existing_hallmark(self):
        """Test getting an existing hallmark."""
        hallmark = get_hallmark("TerL")
        assert hallmark is not None
        assert hallmark.id == "TerL"

    def test_get_nonexistent_hallmark(self):
        """Test getting a non-existent hallmark."""
        hallmark = get_hallmark("NonExistent")
        assert hallmark is None


class TestGetHallmarksByCategory:
    """Test category filtering functions."""

    def test_get_structure_hallmarks(self):
        """Test getting structure hallmarks."""
        hallmarks = get_hallmarks_by_category(EcologicalCategory.STRUCTURE)
        assert len(hallmarks) > 0
        for h in hallmarks:
            assert h.category == EcologicalCategory.STRUCTURE

    def test_get_lysis_hallmarks(self):
        """Test getting lysis hallmarks."""
        hallmarks = get_hallmarks_by_category(EcologicalCategory.LYSIS)
        assert len(hallmarks) > 0
        for h in hallmarks:
            assert h.category == EcologicalCategory.LYSIS


class TestGetHallmarksByGroup:
    """Test group filtering functions."""

    def test_get_caudoviricetes_hallmarks(self):
        """Test getting Caudoviricetes-targeting hallmarks."""
        hallmarks = get_hallmarks_by_group(PhageGroup.CAUDOVIRICETES)
        assert len(hallmarks) > 0
        for h in hallmarks:
            assert PhageGroup.CAUDOVIRICETES in h.target_groups

    def test_get_crass_hallmarks(self):
        """Test getting crAss-targeting hallmarks."""
        hallmarks = get_hallmarks_by_group(PhageGroup.CRASS_LIKE)
        assert len(hallmarks) > 0
        for h in hallmarks:
            assert PhageGroup.CRASS_LIKE in h.target_groups


class TestGetHallmarksByPriority:
    """Test priority filtering functions."""

    def test_get_priority_1_hallmarks(self):
        """Test getting priority 1 hallmarks."""
        hallmarks = get_hallmarks_by_priority(1)
        assert len(hallmarks) > 0
        for h in hallmarks:
            assert h.priority == 1

    def test_get_priority_2_hallmarks(self):
        """Test getting priority 1-2 hallmarks."""
        hallmarks = get_hallmarks_by_priority(2)
        assert len(hallmarks) >= len(get_hallmarks_by_priority(1))


class TestPanelFunctions:
    """Test panel creation functions."""

    def test_get_core_panel(self):
        """Test getting core panel."""
        panel = get_core_panel()
        assert len(panel) > 0
        for h in panel:
            assert h.priority == 1

    def test_get_extended_panel(self):
        """Test getting extended panel."""
        panel = get_extended_panel()
        core = get_core_panel()
        assert len(panel) >= len(core)

    def test_get_full_panel(self):
        """Test getting full panel."""
        panel = get_full_panel()
        assert len(panel) == len(ALL_HALLMARKS)


class TestHallmarkPanel:
    """Test HallmarkPanel class."""

    def test_create_core_panel(self):
        """Test creating core panel."""
        panel = create_core_panel()
        assert panel.name == "core"
        assert len(panel) > 0

    def test_create_extended_panel(self):
        """Test creating extended panel."""
        panel = create_extended_panel()
        assert panel.name == "extended"

    def test_create_full_panel(self):
        """Test creating full panel."""
        panel = create_full_panel()
        assert panel.name == "full"

    def test_panel_statistics(self):
        """Test panel statistics."""
        panel = create_core_panel()
        stats = panel.get_statistics()
        assert stats.total_hallmarks == len(panel)
        assert "structure" in stats.by_category or "lysogeny" in stats.by_category

    def test_panel_to_dict(self):
        """Test panel serialization."""
        panel = create_core_panel()
        data = panel.to_dict()
        assert data["name"] == "core"
        assert "hallmarks" in data
        assert len(data["hallmarks"]) == len(panel)

    def test_panel_yaml_roundtrip(self):
        """Test saving and loading panel from YAML."""
        panel = create_core_panel()

        with tempfile.TemporaryDirectory() as tmpdir:
            path = Path(tmpdir) / "panel.yaml"
            panel.save_yaml(path)

            loaded = HallmarkPanel.load_yaml(path)
            assert loaded.name == panel.name
            assert len(loaded.hallmarks) == len(panel.hallmarks)


class TestGetPanel:
    """Test get_panel function."""

    def test_get_core_panel(self):
        """Test getting core panel by type."""
        panel = get_panel("core")
        assert panel.name == "core"

    def test_get_extended_panel(self):
        """Test getting extended panel by type."""
        panel = get_panel("extended")
        assert panel.name == "extended"

    def test_get_full_panel(self):
        """Test getting full panel by type."""
        panel = get_panel("full")
        assert panel.name == "full"


class TestComparePanels:
    """Test panel comparison."""

    def test_compare_same_panel(self):
        """Test comparing a panel with itself."""
        panel = create_core_panel()
        result = compare_panels(panel, panel)
        assert result["jaccard_similarity"] == 1.0
        assert result["shared"] == len(panel)

    def test_compare_different_panels(self):
        """Test comparing different panels."""
        core = create_core_panel()
        full = create_full_panel()
        result = compare_panels(core, full)
        assert result["panel1_size"] < result["panel2_size"]
        assert len(result["only_in_panel2"]) > 0


class TestHallmarkMapping:
    """Test HallmarkMapping class."""

    def test_mapping_creation(self):
        """Test creating a HallmarkMapping."""
        hallmark = get_hallmark("TerL")
        mapping = HallmarkMapping(hallmark=hallmark)
        assert mapping.hallmark.id == "TerL"
        assert mapping.total_families == 0
        assert not mapping.has_mappings

    def test_mapping_with_families(self):
        """Test mapping with families."""
        from phageprint.databases import ProteinFamily, FunctionalCategory

        hallmark = get_hallmark("TerL")
        family = ProteinFamily(
            family_id="phrog_1",
            source="phrogs",
            name="terminase",
            function="DNA packaging",
            category=FunctionalCategory.HEAD_PACKAGING,
        )
        mapping = HallmarkMapping(hallmark=hallmark, phrogs=[family])
        assert mapping.total_families == 1
        assert mapping.has_mappings

    def test_mapping_summary(self):
        """Test mapping summary string."""
        hallmark = get_hallmark("TerL")
        mapping = HallmarkMapping(hallmark=hallmark)
        summary = mapping.summary()
        assert "TerL" in summary
        assert "PHROGs" in summary


class TestExpectedHallmarks:
    """Test that expected hallmarks are defined."""

    def test_capsid_hallmarks_exist(self):
        """Test that capsid hallmarks exist."""
        assert get_hallmark("MCP_HK97") is not None
        assert get_hallmark("MCP_crAss") is not None
        assert get_hallmark("MCP_Microviridae") is not None

    def test_terminase_hallmarks_exist(self):
        """Test that terminase hallmarks exist."""
        assert get_hallmark("TerL") is not None

    def test_integrase_hallmarks_exist(self):
        """Test that integrase hallmarks exist."""
        assert get_hallmark("Int_Tyr") is not None
        assert get_hallmark("Int_Ser") is not None

    def test_lysis_hallmarks_exist(self):
        """Test that lysis hallmarks exist."""
        assert get_hallmark("Holin") is not None
        assert get_hallmark("Endolysin") is not None

    def test_crass_hallmarks_exist(self):
        """Test that crAss-specific hallmarks exist."""
        assert get_hallmark("crAss_RNAP") is not None

    def test_microviridae_hallmarks_exist(self):
        """Test that Microviridae-specific hallmarks exist."""
        assert get_hallmark("Micro_gpA") is not None

    def test_inoviridae_hallmarks_exist(self):
        """Test that Inoviridae-specific hallmarks exist."""
        assert get_hallmark("Ino_pI") is not None
        assert get_hallmark("Ino_pVIII") is not None

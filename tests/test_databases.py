"""Tests for the databases module."""

import json
import tempfile
from datetime import datetime
from pathlib import Path

import pytest

from phageprint.databases import (
    DEFAULT_DATA_DIR,
    DatabaseMetadata,
    DatabaseNotFoundError,
    FunctionalCategory,
    InvalidDatabaseError,
    PHROGsBackend,
    ProteinFamily,
    SearchResult,
    VALID_DATABASES,
    VOGInfo,
    get_all_status,
    get_backend,
    get_database_status,
    is_database_available,
    load_registry,
    pVOGsBackend,
    register_database,
    save_registry,
    search,
)
from phageprint.databases.cache import clear_database, get_cache_size
from phageprint.databases.exceptions import DownloadError, ParseError


class TestExceptions:
    """Test custom exceptions."""

    def test_database_not_found_error(self):
        """Test DatabaseNotFoundError message."""
        err = DatabaseNotFoundError("phrogs")
        assert "phrogs" in str(err)
        assert "fetch" in str(err).lower()

    def test_download_error(self):
        """Test DownloadError message."""
        err = DownloadError("https://example.com", "Connection refused")
        assert "example.com" in str(err)
        assert "Connection refused" in str(err)

    def test_parse_error(self):
        """Test ParseError message."""
        err = ParseError("/path/to/file.tsv", "Invalid format")
        assert "/path/to/file.tsv" in str(err)
        assert "Invalid format" in str(err)

    def test_invalid_database_error(self):
        """Test InvalidDatabaseError message."""
        err = InvalidDatabaseError("invalid", ["phrogs", "pvogs"])
        assert "invalid" in str(err)
        assert "phrogs" in str(err)


class TestFunctionalCategory:
    """Test functional category enum."""

    def test_category_values(self):
        """Test that categories have expected values."""
        assert FunctionalCategory.LYSIS.value == "lysis"
        assert FunctionalCategory.INTEGRATION.value == "integration and excision"
        assert FunctionalCategory.HEAD_PACKAGING.value == "head and packaging"

    def test_category_is_string_enum(self):
        """Test that categories work as strings."""
        assert isinstance(FunctionalCategory.LYSIS, str)
        assert FunctionalCategory.LYSIS == "lysis"


class TestProteinFamily:
    """Test ProteinFamily dataclass."""

    def test_protein_family_creation(self):
        """Test creating a ProteinFamily."""
        family = ProteinFamily(
            family_id="phrog_1",
            source="phrogs",
            name="major capsid protein",
            function="structural protein",
            category=FunctionalCategory.HEAD_PACKAGING,
        )
        assert family.family_id == "phrog_1"
        assert family.source == "phrogs"
        assert family.category == FunctionalCategory.HEAD_PACKAGING

    def test_protein_family_str(self):
        """Test ProteinFamily string representation."""
        family = ProteinFamily(
            family_id="phrog_1",
            source="phrogs",
            name="major capsid protein",
            function="structural",
            category=FunctionalCategory.HEAD_PACKAGING,
        )
        assert "phrog_1" in str(family)
        assert "major capsid" in str(family)

    def test_matches_query(self):
        """Test query matching."""
        family = ProteinFamily(
            family_id="phrog_123",
            source="phrogs",
            name="terminase large subunit",
            function="DNA packaging",
            category=FunctionalCategory.HEAD_PACKAGING,
        )
        assert family.matches_query("terminase")
        assert family.matches_query("TERMINASE")  # Case insensitive
        assert family.matches_query("phrog_123")
        assert family.matches_query("packaging")
        assert not family.matches_query("integrase")

    def test_is_hallmark_candidate(self):
        """Test hallmark gene detection."""
        # Should be hallmark
        capsid = ProteinFamily(
            family_id="phrog_1",
            source="phrogs",
            name="major capsid protein",
            function="structural",
            category=FunctionalCategory.HEAD_PACKAGING,
        )
        assert capsid.is_hallmark_candidate()

        # Should not be hallmark
        unknown = ProteinFamily(
            family_id="phrog_2",
            source="phrogs",
            name="hypothetical protein",
            function="unknown",
            category=FunctionalCategory.UNKNOWN,
        )
        assert not unknown.is_hallmark_candidate()


class TestDatabaseMetadata:
    """Test DatabaseMetadata dataclass."""

    def test_metadata_creation(self):
        """Test creating DatabaseMetadata."""
        meta = DatabaseMetadata(
            database="phrogs",
            version="v4",
            download_timestamp=datetime.now(),
            file_path=Path("/data/phrogs/phrog_annot_v4.tsv"),
            file_size_bytes=1024,
            family_count=38880,
        )
        assert meta.database == "phrogs"
        assert meta.version == "v4"
        assert meta.family_count == 38880

    def test_metadata_serialization(self):
        """Test to_dict and from_dict."""
        meta = DatabaseMetadata(
            database="phrogs",
            version="v4",
            download_timestamp=datetime(2024, 1, 15, 12, 0, 0),
            file_path=Path("/data/phrogs/file.tsv"),
            file_size_bytes=1024,
            family_count=100,
            additional_files={"hmm": Path("/data/phrogs/hmm")},
        )

        data = meta.to_dict()
        assert data["database"] == "phrogs"
        assert data["version"] == "v4"
        assert "2024-01-15" in data["download_timestamp"]

        # Round-trip
        meta2 = DatabaseMetadata.from_dict(data)
        assert meta2.database == meta.database
        assert meta2.version == meta.version
        assert meta2.family_count == meta.family_count


class TestVOGInfo:
    """Test VOGInfo dataclass."""

    def test_vog_to_protein_family(self):
        """Test converting VOGInfo to ProteinFamily."""
        vog = VOGInfo(
            vog_id="VOG00001",
            description="Terminase large subunit",
            protein_count=500,
            species_count=200,
            category=FunctionalCategory.HEAD_PACKAGING,
        )

        family = vog.to_protein_family()
        assert family.family_id == "VOG00001"
        assert family.source == "pvogs"
        assert family.member_count == 500
        assert family.phage_count == 200


class TestSearchResult:
    """Test SearchResult dataclass."""

    def test_search_result_str(self):
        """Test SearchResult string representation."""
        family = ProteinFamily(
            family_id="phrog_1",
            source="phrogs",
            name="test",
            function="test",
            category=FunctionalCategory.UNKNOWN,
        )
        result = SearchResult(family=family, score=0.85, match_field="name")
        assert "phrog_1" in str(result)
        assert "0.85" in str(result)


class TestCacheRegistry:
    """Test cache and registry functions."""

    def test_save_and_load_registry(self):
        """Test saving and loading registry."""
        with tempfile.TemporaryDirectory() as tmpdir:
            data_dir = Path(tmpdir)

            meta = DatabaseMetadata(
                database="phrogs",
                version="v4",
                download_timestamp=datetime.now(),
                file_path=data_dir / "phrogs" / "file.tsv",
                file_size_bytes=1024,
                family_count=100,
            )

            # Save
            registry = {"phrogs": meta}
            save_registry(registry, data_dir)

            # Load
            loaded = load_registry(data_dir)
            assert "phrogs" in loaded
            assert loaded["phrogs"].version == "v4"

    def test_register_and_get_status(self):
        """Test registering and getting database status."""
        with tempfile.TemporaryDirectory() as tmpdir:
            data_dir = Path(tmpdir)

            # Create a fake data file
            phrogs_dir = data_dir / "phrogs"
            phrogs_dir.mkdir()
            data_file = phrogs_dir / "file.tsv"
            data_file.write_text("test")

            meta = DatabaseMetadata(
                database="phrogs",
                version="v4",
                download_timestamp=datetime.now(),
                file_path=data_file,
                file_size_bytes=4,
                family_count=100,
            )

            register_database(meta, data_dir)

            status = get_database_status("phrogs", data_dir)
            assert status is not None
            assert status.version == "v4"

    def test_is_database_available(self):
        """Test database availability check."""
        with tempfile.TemporaryDirectory() as tmpdir:
            data_dir = Path(tmpdir)

            # Not available initially
            assert not is_database_available("phrogs", data_dir)

    def test_get_all_status(self):
        """Test getting status for all databases."""
        with tempfile.TemporaryDirectory() as tmpdir:
            data_dir = Path(tmpdir)
            status = get_all_status(data_dir)

            # Should have entries for all valid databases
            for db_name in VALID_DATABASES:
                assert db_name in status
                assert "available" in status[db_name]


class TestGetBackend:
    """Test get_backend function."""

    def test_get_phrogs_backend(self):
        """Test getting PHROGs backend."""
        backend = get_backend("phrogs")
        assert isinstance(backend, PHROGsBackend)
        assert backend.name == "phrogs"

    def test_get_pvogs_backend(self):
        """Test getting pVOGs backend."""
        backend = get_backend("pvogs")
        assert isinstance(backend, pVOGsBackend)
        assert backend.name == "pvogs"

    def test_invalid_database_raises_error(self):
        """Test that invalid database raises error."""
        with pytest.raises(InvalidDatabaseError):
            get_backend("invalid_db")


class TestPHROGsBackend:
    """Test PHROGs backend (without network)."""

    def test_backend_initialization(self):
        """Test backend initialization."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = PHROGsBackend(Path(tmpdir))
            assert backend.name == "phrogs"
            assert backend.version == "v4"

    def test_is_available_false_when_not_downloaded(self):
        """Test is_available returns False when not downloaded."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = PHROGsBackend(Path(tmpdir))
            assert not backend.is_available()

    def test_load_raises_when_not_available(self):
        """Test load raises DatabaseNotFoundError when not available."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = PHROGsBackend(Path(tmpdir))
            with pytest.raises(DatabaseNotFoundError):
                backend.load()

    def test_parse_row(self):
        """Test parsing a PHROGs annotation row."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = PHROGsBackend(Path(tmpdir))

            row = {
                "phrog": "123",
                "annot": "major capsid protein",
                "category": "head and packaging",
                "color": "blue",
            }

            family = backend._parse_row(row)
            assert family is not None
            assert family.family_id == "phrog_123"
            assert family.name == "major capsid protein"
            assert family.category == FunctionalCategory.HEAD_PACKAGING


class TestpVOGsBackend:
    """Test pVOGs backend (without network)."""

    def test_backend_initialization(self):
        """Test backend initialization."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = pVOGsBackend(Path(tmpdir))
            assert backend.name == "pvogs"

    def test_category_mapping(self):
        """Test category mapping from descriptions."""
        with tempfile.TemporaryDirectory() as tmpdir:
            backend = pVOGsBackend(Path(tmpdir))

            # Test mapping based on keywords
            assert backend._map_category("Xr", "terminase large subunit") == FunctionalCategory.HEAD_PACKAGING
            assert backend._map_category("Xr", "integrase") == FunctionalCategory.INTEGRATION
            assert backend._map_category("Xr", "endolysin") == FunctionalCategory.LYSIS
            assert backend._map_category("Xh", "hypothetical") == FunctionalCategory.UNKNOWN


class TestSearch:
    """Test unified search functionality."""

    def test_search_no_databases_available(self):
        """Test search when no databases are available."""
        with tempfile.TemporaryDirectory() as tmpdir:
            results = search("capsid", data_dir=Path(tmpdir))
            # Should return empty list, not error
            assert results == []


class TestValidDatabases:
    """Test database validation."""

    def test_valid_databases_list(self):
        """Test that valid databases list contains expected entries."""
        assert "phrogs" in VALID_DATABASES
        assert "pvogs" in VALID_DATABASES
        assert "inphared" in VALID_DATABASES
        assert len(VALID_DATABASES) == 3


class TestDefaultDataDir:
    """Test default data directory."""

    def test_default_data_dir_is_path(self):
        """Test that DEFAULT_DATA_DIR is a Path."""
        assert isinstance(DEFAULT_DATA_DIR, Path)

    def test_default_data_dir_in_home(self):
        """Test that default data dir is under home."""
        assert ".phageprint" in str(DEFAULT_DATA_DIR)

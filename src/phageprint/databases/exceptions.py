"""Custom exceptions for the databases module."""


class DatabaseError(Exception):
    """Base exception for database operations."""

    pass


class DatabaseNotFoundError(DatabaseError):
    """Raised when a requested database is not found or not downloaded."""

    def __init__(self, database: str, message: str | None = None):
        self.database = database
        if message is None:
            message = f"Database '{database}' not found. Run 'phageprint databases fetch {database}' first."
        super().__init__(message)


class DownloadError(DatabaseError):
    """Raised when a download operation fails."""

    def __init__(self, url: str, reason: str):
        self.url = url
        self.reason = reason
        super().__init__(f"Failed to download from {url}: {reason}")


class ParseError(DatabaseError):
    """Raised when parsing database files fails."""

    def __init__(self, file_path: str, reason: str):
        self.file_path = file_path
        self.reason = reason
        super().__init__(f"Failed to parse {file_path}: {reason}")


class InvalidDatabaseError(DatabaseError):
    """Raised when an invalid database name is provided."""

    def __init__(self, database: str, valid_databases: list[str]):
        self.database = database
        self.valid_databases = valid_databases
        valid_str = ", ".join(valid_databases)
        super().__init__(f"Invalid database '{database}'. Valid options: {valid_str}")

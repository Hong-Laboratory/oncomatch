"""Cancer treatment journey reconstruction package."""
from importlib.metadata import PackageNotFoundError, version

try:
    # The single source of truth for the version is `version` in pyproject.toml
    __version__ = version("regimen-matching")
except PackageNotFoundError:  # running from a source tree that was never installed
    __version__ = "unknown"

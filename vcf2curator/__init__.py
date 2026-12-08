"""vcf2curator: transform raw pipeline output into Curator-ready tables."""

from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version

# The version lives only in pyproject.toml; read it from the installed metadata.
try:
    __version__ = version("vcf2curator")
except PackageNotFoundError:  # source tree that was never installed
    __version__ = "0.0.0+unknown"

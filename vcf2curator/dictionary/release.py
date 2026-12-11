"""Read a Dictionary release and its partner gene tables, checked against their manifests.

A release is a directory with ``thin_manifest.tsv`` (columns ``file``, ``sha256``,
``rows``, ``thin_version``) and the ``dictionary_*.tsv`` tables it lists. The
partner gene tables are listed in their own ``MANIFEST.tsv`` (columns ``kind``,
``name``, ``sha256``) beside gzipped gene and exon tables per build; a release that
carries them holds them in its own directory. Every column is read as text. A
directory whose files do not match the manifest is refused.
"""

from __future__ import annotations

import csv
import hashlib
from dataclasses import dataclass
from pathlib import Path

import pandas as pd

from vcf2curator.exceptions import MissingAnnotationError

RELEASE_MANIFEST = "thin_manifest.tsv"
PARTNER_MANIFEST = "MANIFEST.tsv"
PARTNER_TABLES = ("genes_hg19", "exons_hg19", "genes_hg38", "exons_hg38")


@dataclass(frozen=True)
class Release:
    """A Dictionary release.

    Attributes:
        path: Release directory.
        version: The manifest's ``thin_version``.
        manifest: The manifest table.
        tables: Tables by name, without the ``dictionary_`` prefix and ``.tsv`` suffix.
        verified: Whether every file was checked against its sha256.
        partners: The partner gene tables the release carries, or ``None``.
    """

    path: Path
    version: str
    manifest: pd.DataFrame
    tables: dict[str, pd.DataFrame]
    verified: bool
    partners: PartnerModels | None = None

    def table(self, name: str) -> pd.DataFrame:
        """Return one table, e.g. ``"small_variants"`` or ``"exons_hg19"``.

        Raises:
            MissingAnnotationError: If the release has no such table.
        """
        if name not in self.tables:
            raise MissingAnnotationError(f"Dictionary release {self.version} has no table {name}.")
        return self.tables[name]


@dataclass(frozen=True)
class PartnerModels:
    """The partner gene tables: locus, strand and exons of protein-coding genes.

    Attributes:
        path: Directory of the tables.
        version: The manifest's ``version`` row, else the directory name.
        manifest: The manifest table.
        tables: ``genes_hg19``, ``exons_hg19``, ``genes_hg38`` and ``exons_hg38``.
        verified: Whether every file was checked against its sha256.
    """

    path: Path
    version: str
    manifest: pd.DataFrame
    tables: dict[str, pd.DataFrame]
    verified: bool


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_tsv(path: Path) -> pd.DataFrame:
    try:
        return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, quoting=csv.QUOTE_NONE)
    except (OSError, ValueError, pd.errors.ParserError) as exc:
        raise MissingAnnotationError(f"Cannot read {path}: {exc}") from exc


def _directory(path: str | Path, what: str) -> Path:
    directory = Path(path)
    if not directory.is_dir():
        raise MissingAnnotationError(f"{what} directory not found: {directory}")
    return directory.resolve()


def _require_columns(manifest: pd.DataFrame, need: tuple[str, ...], source: Path) -> None:
    missing = [c for c in need if c not in manifest.columns]
    if missing:
        raise MissingAnnotationError(f"{source} lacks columns: {', '.join(missing)}")


def _verify(directory: Path, names: list[str], sha256: list[str]) -> None:
    bad = [n for n, s in zip(names, sha256, strict=True) if _sha256(directory / n) != s]
    if bad:
        raise MissingAnnotationError(f"sha256 mismatch against the manifest: {', '.join(bad)}")


def read_release(path: str | Path, verify: bool = True) -> Release:
    """Read a Dictionary release.

    Args:
        path: Release directory.
        verify: Check every listed file's sha256 against the manifest.

    Returns:
        The release with every ``dictionary_*.tsv`` table it lists.

    Raises:
        MissingAnnotationError: If the directory, the manifest or a listed file is
            missing, or a file does not match its sha256.
    """
    directory = _directory(path, "Dictionary release")
    manifest_path = directory / RELEASE_MANIFEST
    if not manifest_path.is_file():
        raise MissingAnnotationError(f"No {RELEASE_MANIFEST} in {directory}")
    manifest = _read_tsv(manifest_path)
    _require_columns(manifest, ("file", "sha256", "rows", "thin_version"), manifest_path)
    files = manifest["file"].tolist()
    missing = [f for f in files if not (directory / f).is_file()]
    if missing:
        raise MissingAnnotationError(
            f"Files listed in the manifest are missing: {', '.join(missing)}"
        )
    if verify:
        _verify(directory, files, manifest["sha256"].tolist())
    tables = {
        f.removeprefix("dictionary_").removesuffix(".tsv"): _read_tsv(directory / f)
        for f in files
        if f.startswith("dictionary_") and f.endswith(".tsv")
    }
    version = manifest["thin_version"].iloc[0] if len(manifest) else ""
    partners = (
        read_partner_models(directory, verify) if (directory / PARTNER_MANIFEST).is_file() else None
    )
    return Release(directory, version, manifest, tables, verify, partners)


def read_partner_models(path: str | Path, verify: bool = True) -> PartnerModels:
    """Read the partner gene tables.

    Args:
        path: Directory holding ``MANIFEST.tsv`` and the gzipped tables (a release
            directory that carries them, or a directory of their own).
        verify: Check every listed file's sha256 against the manifest.

    Returns:
        The four gene and exon tables.

    Raises:
        MissingAnnotationError: If the directory, the manifest or a required table
            is missing, or a file does not match its sha256.
    """
    directory = _directory(path, "Partner gene tables")
    manifest_path = directory / PARTNER_MANIFEST
    if not manifest_path.is_file():
        raise MissingAnnotationError(f"No {PARTNER_MANIFEST} in {directory}")
    manifest = _read_tsv(manifest_path)
    _require_columns(manifest, ("kind", "name", "sha256"), manifest_path)
    listed = manifest[manifest["kind"] == "file"]
    names = listed["name"].tolist()
    need = [f"partner_{t}.tsv.gz" for t in PARTNER_TABLES]
    missing = [n for n in need if n not in names] + [
        n for n in names if not (directory / n).is_file()
    ]
    if missing:
        raise MissingAnnotationError(f"Partner gene tables lack: {', '.join(missing)}")
    if verify:
        _verify(directory, names, listed["sha256"].tolist())
    tables = {t: _read_tsv(directory / f"partner_{t}.tsv.gz") for t in PARTNER_TABLES}
    versions = manifest.loc[manifest["kind"] == "version", "name"].tolist()
    version = versions[0] if versions else directory.name
    return PartnerModels(directory, version, manifest, tables, verify)

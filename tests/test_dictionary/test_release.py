"""Tests for the Dictionary release and partner gene table readers."""

from __future__ import annotations

import gzip
import hashlib
from pathlib import Path

import pytest

from vcf2curator.dictionary import read_partner_models, read_release
from vcf2curator.exceptions import MissingAnnotationError

# A made-up release: two invented genes, one item per table.
_RELEASE_TABLES = {
    "dictionary_genes.tsv": "symbol\thgnc_id\nGENEA\tHGNC:1\nGENEB\tHGNC:2\n",
    "dictionary_cnv.tsv": "item_id\tsymbol\tevent\nGENEA.amp.001\tGENEA\tamplification\n",
    "dictionary_exons_hg19.tsv": "symbol\tchr\tstart\tend\texon_number\nGENEA\t1\t100\t200\t1\n",
}
_PARTNER_TABLES = {
    "genes": (
        "symbol\thgnc_id\tchr\tstart\tend\tstrand\ttranscript\n"
        "GENEC\tHGNC:3\t2\t1000\t5000\t+\tTX1\n"
    ),
    "exons": "symbol\texon\tstart\tend\tcds_start\tcds_end\nGENEC\t1\t1000\t1100\t1050\t1100\n",
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def release_dir(tmp_path: Path) -> Path:
    """Write the made-up release with its manifest."""
    d = tmp_path / "release"
    d.mkdir()
    lines = ["file\tsha256\trows\tthin_version"]
    (d / "NOTICE.md").write_text("Made-up release for tests.\n")
    lines.append(f"NOTICE.md\t{_sha256(d / 'NOTICE.md')}\t\t9999-01-01a")
    for name, text in _RELEASE_TABLES.items():
        (d / name).write_text(text)
        rows = text.count("\n") - 1
        lines.append(f"{name}\t{_sha256(d / name)}\t{rows}\t9999-01-01a")
    (d / "thin_manifest.tsv").write_text("\n".join(lines) + "\n")
    return d


@pytest.fixture
def partner_dir(tmp_path: Path) -> Path:
    """Write made-up partner gene tables with their manifest."""
    d = tmp_path / "partner_test_v1"
    d.mkdir()
    lines = ["kind\tname\trows\tbytes\tsha256"]
    for build in ("hg19", "hg38"):
        for kind, text in _PARTNER_TABLES.items():
            name = f"partner_{kind}_{build}.tsv.gz"
            (d / name).write_bytes(gzip.compress(text.encode()))
            lines.append(f"file\t{name}\t1\t{(d / name).stat().st_size}\t{_sha256(d / name)}")
    (d / "MANIFEST.tsv").write_text("\n".join(lines) + "\n")
    return d


def test_release_reads_and_verifies(release_dir: Path) -> None:
    rel = read_release(release_dir)
    assert rel.verified
    assert rel.version == "9999-01-01a"
    assert set(rel.tables) == {"genes", "cnv", "exons_hg19"}
    assert rel.table("cnv")["event"].tolist() == ["amplification"]
    # Every column is text, positions included.
    assert rel.table("exons_hg19")["start"].tolist() == ["100"]


def test_release_refuses_a_tampered_file(release_dir: Path) -> None:
    with (release_dir / "dictionary_cnv.tsv").open("a") as handle:
        handle.write("GENEB.amp.002\tGENEB\tamplification\n")
    with pytest.raises(MissingAnnotationError, match="sha256 mismatch"):
        read_release(release_dir)
    assert len(read_release(release_dir, verify=False).table("cnv")) == 2


def test_release_refuses_a_missing_file(release_dir: Path) -> None:
    (release_dir / "dictionary_genes.tsv").unlink()
    with pytest.raises(MissingAnnotationError, match="missing: dictionary_genes.tsv"):
        read_release(release_dir)


def test_release_without_manifest_is_refused(tmp_path: Path) -> None:
    with pytest.raises(MissingAnnotationError, match="No thin_manifest.tsv"):
        read_release(tmp_path)


def test_release_unknown_table_is_refused(release_dir: Path) -> None:
    with pytest.raises(MissingAnnotationError, match="has no table fusions"):
        read_release(release_dir).table("fusions")


def test_partner_models_read_and_verify(partner_dir: Path) -> None:
    pm = read_partner_models(partner_dir)
    assert pm.verified
    assert pm.version == "partner_test_v1"
    assert set(pm.tables) == {"genes_hg19", "exons_hg19", "genes_hg38", "exons_hg38"}
    assert pm.tables["genes_hg19"]["strand"].tolist() == ["+"]


def test_release_carries_its_partner_models(made_up_release_with_partners: Path) -> None:
    release = read_release(made_up_release_with_partners)
    assert release.partners is not None
    assert release.partners.version == "partners_v1"
    assert release.partners.path == made_up_release_with_partners


def test_release_without_partner_models(release_dir: Path) -> None:
    assert read_release(release_dir).partners is None


def test_partner_models_refuse_a_missing_table(partner_dir: Path) -> None:
    manifest = partner_dir / "MANIFEST.tsv"
    lines = [ln for ln in manifest.read_text().splitlines() if "exons_hg38" not in ln]
    manifest.write_text("\n".join(lines) + "\n")
    with pytest.raises(MissingAnnotationError, match="lack: partner_exons_hg38.tsv.gz"):
        read_partner_models(partner_dir)


def test_partner_models_refuse_a_tampered_file(partner_dir: Path) -> None:
    (partner_dir / "partner_genes_hg19.tsv.gz").write_bytes(gzip.compress(b"symbol\nX\n"))
    with pytest.raises(MissingAnnotationError, match="sha256 mismatch"):
        read_partner_models(partner_dir)

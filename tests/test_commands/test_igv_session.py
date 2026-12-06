"""Tests for IGV session XML generation."""

from __future__ import annotations

import xml.etree.ElementTree as ET
from importlib.resources import files
from pathlib import Path

import pytest

from vcf2curator.commands.igv_session import (
    SNV_LAYOUT,
    SV_LAYOUT,
    PathStyle,
    ReferenceTracks,
    SessionInputs,
    SessionLayout,
    bam_color,
    drop_empty_inputs,
    format_path,
    render_session,
)
from vcf2curator.exceptions import InputValidationError


def _touch(path: Path, content: str = "x") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    return path


@pytest.fixture
def inputs(tmp_path: Path) -> SessionInputs:
    data = tmp_path / "results"
    return SessionInputs(
        tumor_bam=_touch(data / "P-1-T-01.bam"),
        normal_bam=_touch(data / "P-1-N-01.bam"),
        tumor_evidence_bam=_touch(data / "P-1-T-01.evidence.bam"),
        normal_evidence_bam=_touch(data / "P-1-N-01.evidence.bam"),
        tumor_segments=_touch(data / "t_segments.bedGraph"),
        tumor_bins=_touch(data / "t_bins.bedGraph"),
        normal_segments=_touch(data / "n_segments.bedGraph"),
        normal_bins=_touch(data / "n_bins.bedGraph"),
        germline_afs=_touch(data / "afs.bedGraph"),
        somatic_vcf=_touch(data / "somatic.vep.vcf"),
        germline_vcf=_touch(data / "germline.vep.vcf"),
        targets=_touch(data / "targets.bed"),
    )


_REFERENCES = ReferenceTracks(
    ar_exons=Path("/ref/igv/AR_exon_genomic_locations.bed"),
    mappability=Path("/ref/igv/wgEncodeCrgMapabilityAlign50mer.bigWig"),
    blacklist=Path("/ref/igv/consensusBlacklist.bed"),
    simple_repeats=Path("/ref/igv/simple_repeats.bed"),
)


def _render(
    layout: SessionLayout,
    inputs: SessionInputs,
    outdir: Path,
    style: PathStyle = PathStyle.ABSOLUTE,
    references: ReferenceTracks = _REFERENCES,
) -> ET.Element:
    template = files("vcf2curator.resources.igv").joinpath(layout.template).read_text()
    xml = render_session(
        template,
        layout,
        inputs,
        outdir=outdir,
        path_style=style,
        genome="hg38",
        references=references,
    )
    return ET.fromstring(xml)


def _resources(root: ET.Element) -> list[str]:
    return [r.attrib["path"] for r in root.iter("Resource")]


def _data_track_names(root: ET.Element) -> list[str]:
    panel = next(p for p in root.iter("Panel") if p.get("name") == "DataPanel")
    return [t.attrib["name"] for t in panel.iter("Track")]


def _alignment_panels(root: ET.Element) -> list[str]:
    return [p.attrib["name"] for p in root.iter("Panel") if p.get("name", "").endswith(".bam")]


def test_snv_session_tracks_in_order(inputs: SessionInputs, tmp_path: Path) -> None:
    root = _render(SNV_LAYOUT, inputs, tmp_path / "out")
    assert _alignment_panels(root) == ["P-1-T-01.bam", "P-1-N-01.bam"]
    assert _data_track_names(root) == [
        "gDNA_segments",
        "gDNA_bins",
        "tDNA_segments",
        "tDNA_bins",
        "SNP_tDNA",
        "SOMATIC VEP VCF",
        "GERMLINE VEP VCF",
    ]


def test_sv_session_has_evidence_bams_and_no_vcfs(inputs: SessionInputs, tmp_path: Path) -> None:
    root = _render(SV_LAYOUT, inputs, tmp_path / "out")
    assert _alignment_panels(root) == [
        "P-1-T-01.bam",
        "P-1-N-01.bam",
        "P-1-T-01.evidence.bam",
        "P-1-N-01.evidence.bam",
    ]
    assert "SOMATIC VEP VCF" not in _data_track_names(root)
    assert not any(p.endswith(".vcf") for p in _resources(root))


def test_absolute_paths_and_options(inputs: SessionInputs, tmp_path: Path) -> None:
    root = _render(SNV_LAYOUT, inputs, tmp_path / "out")
    resources = _resources(root)
    assert resources[0] == str(inputs.targets)  # capture BED first, as legacy
    assert str(inputs.tumor_bam) in resources
    assert "/ref/igv/consensusBlacklist.bed" in resources
    assert root.attrib["genome"] == "hg38"
    track_ids = [t.attrib["id"] for t in root.iter("Track")]
    assert "hg38_genes" in track_ids
    assert f"{inputs.tumor_bam}_coverage" in track_ids


def test_relative_paths(inputs: SessionInputs, tmp_path: Path) -> None:
    root = _render(SNV_LAYOUT, inputs, tmp_path / "out", PathStyle.RELATIVE)
    assert "../results/P-1-T-01.bam" in _resources(root)
    # Reference tracks stay absolute.
    assert "/ref/igv/simple_repeats.bed" in _resources(root)


def test_missing_roles_are_left_out(tmp_path: Path) -> None:
    only_bam = SessionInputs(tumor_bam=_touch(tmp_path / "t.bam"))
    root = _render(SNV_LAYOUT, only_bam, tmp_path)
    assert _alignment_panels(root) == ["t.bam"]
    assert _data_track_names(root) == []


def test_paths_are_xml_escaped(tmp_path: Path) -> None:
    bam = _touch(tmp_path / 'a&b"c.bam')
    root = _render(SV_LAYOUT, SessionInputs(tumor_bam=bam), tmp_path)
    assert str(bam) in _resources(root)


def test_drop_empty_inputs_warns(tmp_path: Path, caplog: pytest.LogCaptureFixture) -> None:
    empty = _touch(tmp_path / "empty.bedGraph", "")
    bam = _touch(tmp_path / "t.bam")
    kept = drop_empty_inputs(SessionInputs(tumor_bam=bam, tumor_bins=empty))
    assert kept == SessionInputs(tumor_bam=bam)
    assert "--tumor-bins" in caplog.text


def test_invalid_template_placeholder(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError, match="placeholder"):
        render_session(
            "<Session>{unknown}</Session>",
            SNV_LAYOUT,
            SessionInputs(),
            outdir=tmp_path,
            path_style=PathStyle.ABSOLUTE,
            genome="hg19",
            references=ReferenceTracks(),
        )


def _feature_tracks(root: ET.Element) -> dict[str, str]:
    panel = next(p for p in root.iter("Panel") if p.get("name") == "FeaturePanel")
    return {t.attrib["id"]: t.attrib["name"] for t in panel.iter("Track")}


@pytest.mark.parametrize("layout", [SNV_LAYOUT, SV_LAYOUT])
def test_reference_tracks_come_from_the_given_files(layout: SessionLayout, tmp_path: Path) -> None:
    references = ReferenceTracks(
        ar_exons=Path("/a/ar.bed"),
        mappability=Path("/b/map50.bigWig"),
        blacklist=Path("/c/black.bed"),
        simple_repeats=Path("/d/repeats.bed"),
    )
    root = _render(layout, SessionInputs(), tmp_path, references=references)
    assert _resources(root)[:4] == [
        "/a/ar.bed",
        "/b/map50.bigWig",
        "/c/black.bed",
        "/d/repeats.bed",
    ]
    tracks = _feature_tracks(root)
    assert tracks["/a/ar.bed"] == "ar.bed"
    assert tracks["/b/map50.bigWig"] == "map50.bigWig"
    assert tracks["/c/black.bed"] == "black.bed"
    assert tracks["/d/repeats.bed"] == "tb_simpleRepeat"


@pytest.mark.parametrize("layout", [SNV_LAYOUT, SV_LAYOUT])
def test_omitted_reference_files_leave_their_tracks_out(
    layout: SessionLayout, tmp_path: Path
) -> None:
    references = ReferenceTracks(blacklist=Path("/c/black.bed"))
    root = _render(layout, SessionInputs(), tmp_path, references=references)
    assert _resources(root)[0] == "/c/black.bed"
    assert len([r for r in _resources(root) if r.startswith("/")]) == 1
    assert set(_feature_tracks(root)) - {"Reference sequence", "hg38_genes"} == {
        "/c/black.bed",
        "https://s3.amazonaws.com/igv.org.genomes/hg38/ensGene.txt.gz",
    }


def test_reference_dir_placeholder_is_no_longer_filled(tmp_path: Path) -> None:
    with pytest.raises(InputValidationError, match="placeholder"):
        render_session(
            '<Resource path="{reference_dir}/x.bed"/>',
            SNV_LAYOUT,
            SessionInputs(),
            outdir=tmp_path,
            path_style=PathStyle.ABSOLUTE,
            genome="hg19",
            references=_REFERENCES,
        )


@pytest.mark.parametrize(
    ("name", "color"),
    [
        ("P-1-T-01_DEL.bam", "53,116,199"),
        ("P-1-CFDNA-01_TRA.bam", "239,133,62"),
        ("P-1-N-01_INV.bam", "69,136,51"),
        ("P-1-T-01.bam", "175,175,175"),
    ],
)
def test_bam_color(name: str, color: str) -> None:
    assert bam_color(name) == color


def test_format_path_relative_to_sibling(tmp_path: Path) -> None:
    file = _touch(tmp_path / "a" / "x.bam")
    assert format_path(file, tmp_path / "b", PathStyle.RELATIVE) == "../a/x.bam"


@pytest.fixture
def staged_bam(tmp_path: Path) -> Path:
    """A BAM staged as a symlink, as Nextflow does in a work directory."""
    target = _touch(tmp_path / "upstream" / "t.bam")
    link = tmp_path / "work" / "bams" / "t.bam"
    link.parent.mkdir(parents=True)
    link.symlink_to(target)
    return link


def test_format_path_relative_keeps_symlink(staged_bam: Path, tmp_path: Path) -> None:
    outdir = tmp_path / "work" / "igv"
    assert format_path(staged_bam, outdir, PathStyle.RELATIVE) == "../bams/t.bam"


def test_format_path_absolute_keeps_symlink(staged_bam: Path, tmp_path: Path) -> None:
    assert format_path(staged_bam, tmp_path, PathStyle.ABSOLUTE) == str(staged_bam)

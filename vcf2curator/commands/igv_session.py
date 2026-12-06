"""``igv-session`` commands: per-sample input files -> IGV session XML files.

Replaces the session part of the legacy ``generate_symlinks.py``. Two
subcommands, each writing one session into ``--outdir``:

* ``igv-session snvs`` -> ``igv_session_snps.xml``
* ``igv-session svs``  -> ``igv_session_sv.xml``

Behavioural notes vs. the legacy script (intentional, flagged for review):

* Inputs are given per role on the command line; no symlinks, no directory
  scanning and no filename-regex classification. Each session takes its own
  BAMs, so e.g. clipoverlap BAMs can go to the SNV session and nodups BAMs to
  the SV session, as in legacy.
* Tracks are named by role (``tDNA_segments``, ``SOMATIC VEP VCF``, ...), not
  derived from file names; BAM tracks keep the file name.
* Only tumor/normal BAMs and GRIDSS evidence BAMs are supported. nodups,
  markdups, clipoverlap selection, ``.mut`` and ``.gtf`` tracks and the WGS
  mode are dropped. Omit ``--somatic-vcf``/``--germline-vcf`` to leave VCFs out.
* Genome and each reference track file (mappability, AR exons, blacklist,
  simple repeats) are options instead of fixed ``hg19`` and files in
  ``/nfs/PROBIO/for_igv``. An omitted reference file leaves its track out.
* Missing input files fail; empty input files are skipped with a warning.
* Paths are written as given (made absolute); symlinks are not followed.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass, field, fields
from enum import StrEnum
from importlib.resources import files
from pathlib import Path
from typing import Annotated, Any
from xml.sax.saxutils import escape

import typer

from vcf2curator.commands._shared import QuietOpt, VerboseOpt, fail
from vcf2curator.exceptions import InputValidationError, Vcf2CuratorError
from vcf2curator.logging_config import configure_logging, get_logger

logger = get_logger()

SNV_SESSION_NAME = "igv_session_snps.xml"
SV_SESSION_NAME = "igv_session_sv.xml"

_TEMPLATES = files("vcf2curator.resources.igv")
_SNV_TEMPLATE = "igv_session_snvs.xml"
_SV_TEMPLATE = "igv_session_svs.xml"

# Alignment track colour by SV type in the BAM file name; grey otherwise.
_BAM_SV_TYPE = re.compile(r".*-(N|CFDNA|T)-.*(DEL|DUP|INV|TRA)\.bam$")
_SV_TYPE_COLORS = {
    "DEL": "53,116,199",
    "TRA": "239,133,62",
    "DUP": "204,55,48",
    "INV": "69,136,51",
}
_DEFAULT_BAM_COLOR = "175,175,175"

_RESOURCE = '<Resource path="{path}"/>'

_PANEL = """<Panel height="{height}" width="{width}" name="{name}">
        {tracks}
    </Panel>"""

_ALIGNMENT_TRACKS = """<Track autoScale="true" clazz="org.broad.igv.sam.CoverageTrack" color="{color}" colorScale="ContinuousColorScale;0.0;927.0;255,255,255;{color}" fontSize="10" id="{path}_coverage" name="{name} Coverage" snpThreshold="0.0001" visible="true">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="1503.0" minimum="0.0" type="LINEAR"/>
        </Track>
        <Track clazz="org.broad.igv.sam.SpliceJunctionTrack" fontSize="10" height="60" id="{path}_junctions" name="{name} Junctions" visible="false"/>
        <Track clazz="org.broad.igv.sam.AlignmentTrack" displayMode="EXPANDED" experimentType="OTHER" fontSize="10" id="{path}" name="{name}" visible="true">
            <RenderOptions colorOption="READ_STRAND"/>
        </Track>"""  # noqa: E501 - IGV track XML kept on one line per element

_SEGMENTS_TRACK = """<Track autoScale="false" clazz="org.broad.igv.track.DataSourceTrack" displayMode="EXPANDED" fontSize="10" height="80" id="{path}" name="{name}" altColor="0,0,255" color="255,0,0" renderer="BAR_CHART" visible="true" windowFunction="mean">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="2.0" minimum="-1.0" type="LINEAR"/>
        </Track>"""  # noqa: E501

_BINS_TRACK = """<Track autoScale="false" clazz="org.broad.igv.track.DataSourceTrack" displayMode="EXPANDED" fontSize="10" height="80" id="{path}" name="{name}" altColor="0,0,255" color="255,0,0" renderer="SCATTER_PLOT" visible="true" windowFunction="mean">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="2.0" minimum="-1.0" type="LINEAR"/>
        </Track>"""  # noqa: E501

_AFS_TRACK = """<Track clazz="org.broad.igv.track.DataSourceTrack" displayMode="EXPANDED" fontSize="10" height="80" id="{path}" name="{name}" renderer="SCATTER_PLOT" color="0,0,0" visible="true" windowFunction="mean">
            <DataRange baseline="0.5" drawBaseline="true" flipAxis="false" maximum="1" minimum="0" type="LINEAR"/>
        </Track>"""  # noqa: E501

_VCF_TRACK = '<Track clazz="org.broad.igv.variant.VariantTrack" color="0,0,178" displayMode="EXPANDED" fontSize="10" id="{path}" name="{name}" siteColorMode="ALLELE_FREQUENCY" squishedHeight="1" visible="true"/>'  # noqa: E501

_CAPTURE_BED_TRACK = '<Track clazz="org.broad.igv.track.FeatureTrack" color="0,0,178" colorScale="ContinuousColorScale;0.0;103.0;255,255,255;0,0,178" fontSize="10" id="{path}" name="{name}" visible="true"/>'  # noqa: E501

_MAPPABILITY_TRACK = """<Track altColor="0,0,178" autoScale="false" clazz="org.broad.igv.track.DataSourceTrack" color="0,0,178" fontSize="10" id="{path}" name="{name}" renderer="BAR_CHART" visible="true" windowFunction="mean">
            <DataRange baseline="0.0" drawBaseline="true" flipAxis="false" maximum="0.9424266" minimum="0.0" type="LINEAR"/>
        </Track>"""  # noqa: E501

_AR_EXONS_TRACK = '<Track altColor="0,0,178" clazz="org.broad.igv.track.FeatureTrack" color="0,0,178" colorScale="ContinuousColorScale;0.0;0.0;255,255,255;0,0,178" fontSize="10" id="{path}" name="{name}" visible="true"/>'  # noqa: E501

_BLACKLIST_TRACK = '<Track altColor="0,0,178" clazz="org.broad.igv.track.FeatureTrack" color="0,0,178" colorScale="ContinuousColorScale;0.0;5.0;255,255,255;0,0,178" fontSize="10" id="{path}" name="{name}" visible="true"/>'  # noqa: E501

_SIMPLE_REPEATS_TRACK = '<Track altColor="0,0,178" clazz="org.broad.igv.track.FeatureTrack" color="0,0,178" colorScale="ContinuousColorScale;0.0;1798.0;255,255,255;0,0,178" fontSize="10" id="{path}" name="{name}" visible="true"/>'  # noqa: E501


class PathStyle(StrEnum):
    """How input file paths are written into the session."""

    ABSOLUTE = "absolute"
    RELATIVE = "relative"


class TrackKind(StrEnum):
    """Track layout used for an input file."""

    ALIGNMENT = "alignment"
    SEGMENTS = "segments"
    BINS = "bins"
    AFS = "afs"
    VCF = "vcf"


_DATA_TRACK_TEMPLATES = {
    TrackKind.SEGMENTS: _SEGMENTS_TRACK,
    TrackKind.BINS: _BINS_TRACK,
    TrackKind.AFS: _AFS_TRACK,
    TrackKind.VCF: _VCF_TRACK,
}


@dataclass(frozen=True)
class SessionInputs:
    """Per-sample input files; ``None`` means not given (or skipped as empty).

    Attributes:
        tumor_bam: Tumor alignment BAM.
        normal_bam: Normal alignment BAM.
        tumor_evidence_bam: Tumor GRIDSS evidence BAM (SV session only).
        normal_evidence_bam: Normal GRIDSS evidence BAM (SV session only).
        tumor_segments: Tumor CNV segments bedGraph.
        tumor_bins: Tumor CNV bins (profile) bedGraph.
        normal_segments: Normal CNV segments bedGraph.
        normal_bins: Normal CNV bins (profile) bedGraph.
        germline_afs: Germline SNP allele frequencies in the tumor (bedGraph).
        somatic_vcf: Somatic VEP VCF (SNV session only).
        germline_vcf: Germline VEP VCF (SNV session only).
        targets: Capture targets BED.
    """

    tumor_bam: Path | None = None
    normal_bam: Path | None = None
    tumor_evidence_bam: Path | None = None
    normal_evidence_bam: Path | None = None
    tumor_segments: Path | None = None
    tumor_bins: Path | None = None
    normal_segments: Path | None = None
    normal_bins: Path | None = None
    germline_afs: Path | None = None
    somatic_vcf: Path | None = None
    germline_vcf: Path | None = None
    targets: Path | None = None


@dataclass(frozen=True)
class ReferenceTracks:
    """Reference annotation files shown in every session; ``None`` leaves a track out.

    Field order is the order of their ``Resource`` entries in the session.

    Attributes:
        ar_exons: AR exon locations BED.
        mappability: Mappability bigWig (e.g. ``wgEncodeCrgMapabilityAlign50mer.bigWig``).
        blacklist: Blacklisted regions BED (e.g. ``consensusBlacklist.bed``).
        simple_repeats: Simple repeats BED.
    """

    ar_exons: Path | None = None
    mappability: Path | None = None
    blacklist: Path | None = None
    simple_repeats: Path | None = None


# Track XML and fixed track name (``None`` uses the file name) per reference file;
# each fills the template placeholder ``{<field>_track}``.
_REFERENCE_TRACK_XML: dict[str, tuple[str, str | None]] = {
    "ar_exons": (_AR_EXONS_TRACK, None),
    "mappability": (_MAPPABILITY_TRACK, None),
    "blacklist": (_BLACKLIST_TRACK, None),
    "simple_repeats": (_SIMPLE_REPEATS_TRACK, "tb_simpleRepeat"),
}


@dataclass(frozen=True)
class TrackSpec:
    """One input role placed in a session.

    Attributes:
        role: ``SessionInputs`` attribute holding the file.
        kind: Track layout.
        name: Track name; ``None`` uses the file name.
    """

    role: str
    kind: TrackKind
    name: str | None = None


@dataclass(frozen=True)
class SessionLayout:
    """Output name, template, track order and alignment panel size for one session.

    Attributes:
        filename: Session file name written into ``--outdir``.
        template: Bundled template file name.
        tracks: Tracks in display order.
        panel_height: Height of each alignment panel.
        panel_width: Width of each alignment panel.
    """

    filename: str
    template: str
    tracks: tuple[TrackSpec, ...]
    panel_height: int
    panel_width: int


_CNV_AND_AFS_TRACKS = (
    TrackSpec("normal_segments", TrackKind.SEGMENTS, "gDNA_segments"),
    TrackSpec("normal_bins", TrackKind.BINS, "gDNA_bins"),
    TrackSpec("tumor_segments", TrackKind.SEGMENTS, "tDNA_segments"),
    TrackSpec("tumor_bins", TrackKind.BINS, "tDNA_bins"),
    TrackSpec("germline_afs", TrackKind.AFS, "SNP_tDNA"),
)

# Track (and Resource) order follows the legacy sessions: somatic before
# germline, tumor before normal.
SNV_LAYOUT = SessionLayout(
    filename=SNV_SESSION_NAME,
    template=_SNV_TEMPLATE,
    tracks=(
        TrackSpec("tumor_bam", TrackKind.ALIGNMENT),
        TrackSpec("normal_bam", TrackKind.ALIGNMENT),
        *_CNV_AND_AFS_TRACKS,
        TrackSpec("somatic_vcf", TrackKind.VCF, "SOMATIC VEP VCF"),
        TrackSpec("germline_vcf", TrackKind.VCF, "GERMLINE VEP VCF"),
    ),
    panel_height=250,
    panel_width=1800,
)

SV_LAYOUT = SessionLayout(
    filename=SV_SESSION_NAME,
    template=_SV_TEMPLATE,
    tracks=(
        TrackSpec("tumor_bam", TrackKind.ALIGNMENT),
        TrackSpec("normal_bam", TrackKind.ALIGNMENT),
        TrackSpec("tumor_evidence_bam", TrackKind.ALIGNMENT),
        TrackSpec("normal_evidence_bam", TrackKind.ALIGNMENT),
        *_CNV_AND_AFS_TRACKS,
    ),
    panel_height=50,
    panel_width=2543,
)


@dataclass
class _SessionParts:
    resources: list[str] = field(default_factory=list)
    data_tracks: list[str] = field(default_factory=list)
    alignment_panels: list[str] = field(default_factory=list)


# -- inputs -----------------------------------------------------------------


def drop_empty_inputs(inputs: SessionInputs) -> SessionInputs:
    """Return ``inputs`` with empty files set to ``None``, warning for each."""
    kept: dict[str, Path | None] = {}
    for f in fields(inputs):
        path: Path | None = getattr(inputs, f.name)
        if path is not None and path.stat().st_size == 0:
            logger.warning("Skipping empty file for --%s: %s", f.name.replace("_", "-"), path)
            path = None
        kept[f.name] = path
    return SessionInputs(**kept)


def _has_index(bam: Path) -> bool:
    return bam.with_name(bam.name + ".bai").exists() or bam.with_suffix(".bai").exists()


def _warn_missing_bam_indexes(inputs: SessionInputs) -> None:
    for bam in (
        inputs.tumor_bam,
        inputs.normal_bam,
        inputs.tumor_evidence_bam,
        inputs.normal_evidence_bam,
    ):
        if bam is not None and not _has_index(bam):
            logger.warning("No .bai index next to %s; IGV cannot load it without one", bam)


def _warn_missing_references(references: ReferenceTracks) -> None:
    # Sessions are often opened on another host, so a missing reference file only warns.
    for f in fields(references):
        path: Path | None = getattr(references, f.name)
        if path is not None and not path.is_file():
            logger.warning(
                "Reference file for --%s does not exist on this host: %s",
                f.name.replace("_", "-"),
                path,
            )


# -- rendering --------------------------------------------------------------


def _attr(value: str) -> str:
    """Escape a value for a double-quoted XML attribute."""
    return escape(value, {'"': "&quot;"})


def format_path(path: Path, outdir: Path, style: PathStyle) -> str:
    """Render an input path as absolute or relative to ``outdir``.

    Symlinks are not followed: Nextflow stages inputs as symlinks into work
    directories that are deleted after publishing.
    """
    absolute = os.path.abspath(path)
    if style is PathStyle.RELATIVE:
        return os.path.relpath(absolute, os.path.abspath(outdir))
    return absolute


def bam_color(bam_name: str) -> str:
    """Return the alignment track colour for a BAM file name."""
    match = _BAM_SV_TYPE.search(bam_name)
    return _SV_TYPE_COLORS[match.group(2)] if match else _DEFAULT_BAM_COLOR


def _add_track(
    parts: _SessionParts, spec: TrackSpec, file: Path, path: str, layout: SessionLayout
) -> None:
    parts.resources.append(_RESOURCE.format(path=_attr(path)))
    if spec.kind is TrackKind.ALIGNMENT:
        tracks = _ALIGNMENT_TRACKS.format(
            path=_attr(path), name=_attr(file.name), color=bam_color(file.name)
        )
        parts.alignment_panels.append(
            _PANEL.format(
                height=layout.panel_height,
                width=layout.panel_width,
                name=_attr(file.name),
                tracks=tracks,
            )
        )
        return
    name = spec.name or file.name
    parts.data_tracks.append(
        _DATA_TRACK_TEMPLATES[spec.kind].format(path=_attr(path), name=_attr(name))
    )


def _reference_tracks(parts: _SessionParts, references: ReferenceTracks) -> dict[str, str]:
    """Add the given reference files' resources; return the track placeholder values."""
    tracks: dict[str, str] = {}
    for f in fields(references):
        file: Path | None = getattr(references, f.name)
        xml, name = _REFERENCE_TRACK_XML[f.name]
        if file is None:
            tracks[f"{f.name}_track"] = ""
            continue
        path = _attr(os.path.abspath(file))
        parts.resources.append(_RESOURCE.format(path=path))
        tracks[f"{f.name}_track"] = xml.format(path=path, name=_attr(name or file.name))
    return tracks


def render_session(
    template: str,
    layout: SessionLayout,
    inputs: SessionInputs,
    *,
    outdir: Path,
    path_style: PathStyle,
    genome: str,
    references: ReferenceTracks,
) -> str:
    """Fill a session template with the tracks of ``layout``.

    Args:
        template: Template text with ``{resources}``, ``{data_tracks}``,
            ``{alignment_panels}``, ``{capture_bed_track}``, ``{genome}``,
            ``{mappability_track}``, ``{ar_exons_track}``, ``{blacklist_track}`` and
            ``{simple_repeats_track}`` placeholders.
        layout: Track order and alignment panel size.
        inputs: Input files; ``None`` roles are left out.
        outdir: Directory the session is written to (base for relative paths).
        path_style: Absolute or relative input paths.
        genome: IGV genome ID.
        references: Reference annotation files, always written as absolute paths.

    Raises:
        InputValidationError: If the template has unknown or malformed placeholders.
    """
    parts = _SessionParts()
    for spec in layout.tracks:
        file: Path | None = getattr(inputs, spec.role)
        if file is not None:
            _add_track(parts, spec, file, format_path(file, outdir, path_style), layout)

    capture_bed_track = ""
    if inputs.targets is not None:
        path = _attr(format_path(inputs.targets, outdir, path_style))
        parts.resources.insert(0, _RESOURCE.format(path=path))
        capture_bed_track = _CAPTURE_BED_TRACK.format(path=path, name=_attr(inputs.targets.name))
    reference_tracks = _reference_tracks(parts, references)

    try:
        return template.format(
            resources="\n        ".join(parts.resources),
            data_tracks="\n        ".join(parts.data_tracks),
            alignment_panels="\n    ".join(parts.alignment_panels),
            capture_bed_track=capture_bed_track,
            genome=_attr(genome),
            **reference_tracks,
        )
    except (KeyError, IndexError, ValueError) as exc:
        raise InputValidationError(f"Session template has an invalid placeholder: {exc}") from exc


def _read_template(custom: Path | None, bundled: str) -> str:
    if custom is None:
        return _TEMPLATES.joinpath(bundled).read_text(encoding="utf-8")
    try:
        return custom.read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise InputValidationError(f"Could not read template {custom}: {exc}") from exc


# -- writing ----------------------------------------------------------------


def write_session(
    layout: SessionLayout,
    inputs: SessionInputs,
    *,
    outdir: Path,
    references: ReferenceTracks,
    genome: str,
    path_style: PathStyle,
    template: Path | None,
    dry_run: bool,
) -> None:
    """Validate the inputs, render one session and write it to ``outdir``.

    Domain errors are logged and exit non-zero via ``fail``.
    """
    try:
        if all(getattr(inputs, f.name) is None for f in fields(inputs)):
            raise InputValidationError("No input files given.")
        inputs = drop_empty_inputs(inputs)
        _warn_missing_bam_indexes(inputs)
        _warn_missing_references(references)
        xml = render_session(
            _read_template(template, layout.template),
            layout,
            inputs,
            outdir=outdir,
            path_style=path_style,
            genome=genome,
            references=references,
        )
    except Vcf2CuratorError as exc:
        fail(exc)

    output = outdir / layout.filename
    if dry_run:
        logger.info("Dry run: would write %s", output)
        return
    outdir.mkdir(parents=True, exist_ok=True)
    output.write_text(xml, encoding="utf-8")
    logger.info("Wrote %s", output)


# -- CLI --------------------------------------------------------------------


def _file_option(flag: str, help_text: str) -> Any:
    return typer.Option(flag, exists=True, dir_okay=False, help=help_text)


igv_session_app = typer.Typer(
    no_args_is_help=True,
    help="Write an IGV session file (SNV or SV) for one sample's results.",
)

# Options shared by both subcommands.
OutdirOpt = Annotated[Path, typer.Option("--outdir", "-o", help="Directory for the session file.")]


def _reference_option(flag: str, help_text: str) -> Any:
    # No existence check: the session may be opened on a host where these paths exist.
    return typer.Option(flag, dir_okay=False, help=f"{help_text} Omit to leave the track out.")


ArExonsOpt = Annotated[Path | None, _reference_option("--ar-exons", "AR exon locations BED.")]
MappabilityOpt = Annotated[
    Path | None,
    _reference_option("--mappability", "Mappability bigWig (wgEncodeCrgMapabilityAlign50mer)."),
]
BlacklistOpt = Annotated[
    Path | None, _reference_option("--blacklist", "Blacklisted regions BED (consensusBlacklist).")
]
SimpleRepeatsOpt = Annotated[
    Path | None, _reference_option("--simple-repeats", "Simple repeats BED.")
]
GenomeOpt = Annotated[str, typer.Option("--genome", help="IGV genome ID.")]
TumorBamOpt = Annotated[Path | None, _file_option("--tumor-bam", "Tumor BAM.")]
NormalBamOpt = Annotated[Path | None, _file_option("--normal-bam", "Normal BAM.")]
TumorSegmentsOpt = Annotated[
    Path | None, _file_option("--tumor-segments", "Tumor CNV segments bedGraph.")
]
TumorBinsOpt = Annotated[Path | None, _file_option("--tumor-bins", "Tumor CNV bins bedGraph.")]
NormalSegmentsOpt = Annotated[
    Path | None, _file_option("--normal-segments", "Normal CNV segments bedGraph.")
]
NormalBinsOpt = Annotated[Path | None, _file_option("--normal-bins", "Normal CNV bins bedGraph.")]
GermlineAfsOpt = Annotated[
    Path | None, _file_option("--germline-afs", "Germline SNP allele frequencies bedGraph.")
]
TargetsOpt = Annotated[Path | None, _file_option("--targets", "Capture targets BED.")]
PathStyleOpt = Annotated[
    PathStyle,
    typer.Option("--path-style", help="Write input paths absolute or relative to --outdir."),
]
TemplateOpt = Annotated[
    Path | None, _file_option("--template", "Override the bundled session template.")
]
DryRunOpt = Annotated[
    bool, typer.Option("--dry-run", help="Validate inputs without writing the session.")
]


@igv_session_app.command("snvs")
def snvs(
    outdir: OutdirOpt,
    genome: GenomeOpt = "hg19",
    ar_exons: ArExonsOpt = None,
    mappability: MappabilityOpt = None,
    blacklist: BlacklistOpt = None,
    simple_repeats: SimpleRepeatsOpt = None,
    tumor_bam: TumorBamOpt = None,
    normal_bam: NormalBamOpt = None,
    tumor_segments: TumorSegmentsOpt = None,
    tumor_bins: TumorBinsOpt = None,
    normal_segments: NormalSegmentsOpt = None,
    normal_bins: NormalBinsOpt = None,
    germline_afs: GermlineAfsOpt = None,
    somatic_vcf: Annotated[Path | None, _file_option("--somatic-vcf", "Somatic VEP VCF.")] = None,
    germline_vcf: Annotated[
        Path | None, _file_option("--germline-vcf", "Germline VEP VCF.")
    ] = None,
    targets: TargetsOpt = None,
    path_style: PathStyleOpt = PathStyle.ABSOLUTE,
    template: TemplateOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
    quiet: QuietOpt = False,
) -> None:
    """Write the SNV session (igv_session_snps.xml)."""
    configure_logging(verbose=verbose, quiet=quiet)
    inputs = SessionInputs(
        tumor_bam=tumor_bam,
        normal_bam=normal_bam,
        tumor_segments=tumor_segments,
        tumor_bins=tumor_bins,
        normal_segments=normal_segments,
        normal_bins=normal_bins,
        germline_afs=germline_afs,
        somatic_vcf=somatic_vcf,
        germline_vcf=germline_vcf,
        targets=targets,
    )
    write_session(
        SNV_LAYOUT,
        inputs,
        outdir=outdir,
        references=ReferenceTracks(
            ar_exons=ar_exons,
            mappability=mappability,
            blacklist=blacklist,
            simple_repeats=simple_repeats,
        ),
        genome=genome,
        path_style=path_style,
        template=template,
        dry_run=dry_run,
    )


@igv_session_app.command("svs")
def svs(
    outdir: OutdirOpt,
    genome: GenomeOpt = "hg19",
    ar_exons: ArExonsOpt = None,
    mappability: MappabilityOpt = None,
    blacklist: BlacklistOpt = None,
    simple_repeats: SimpleRepeatsOpt = None,
    tumor_bam: TumorBamOpt = None,
    normal_bam: NormalBamOpt = None,
    tumor_evidence_bam: Annotated[
        Path | None, _file_option("--tumor-evidence-bam", "Tumor GRIDSS evidence BAM.")
    ] = None,
    normal_evidence_bam: Annotated[
        Path | None, _file_option("--normal-evidence-bam", "Normal GRIDSS evidence BAM.")
    ] = None,
    tumor_segments: TumorSegmentsOpt = None,
    tumor_bins: TumorBinsOpt = None,
    normal_segments: NormalSegmentsOpt = None,
    normal_bins: NormalBinsOpt = None,
    germline_afs: GermlineAfsOpt = None,
    targets: TargetsOpt = None,
    path_style: PathStyleOpt = PathStyle.ABSOLUTE,
    template: TemplateOpt = None,
    dry_run: DryRunOpt = False,
    verbose: VerboseOpt = False,
    quiet: QuietOpt = False,
) -> None:
    """Write the SV session (igv_session_sv.xml)."""
    configure_logging(verbose=verbose, quiet=quiet)
    inputs = SessionInputs(
        tumor_bam=tumor_bam,
        normal_bam=normal_bam,
        tumor_evidence_bam=tumor_evidence_bam,
        normal_evidence_bam=normal_evidence_bam,
        tumor_segments=tumor_segments,
        tumor_bins=tumor_bins,
        normal_segments=normal_segments,
        normal_bins=normal_bins,
        germline_afs=germline_afs,
        targets=targets,
    )
    write_session(
        SV_LAYOUT,
        inputs,
        outdir=outdir,
        references=ReferenceTracks(
            ar_exons=ar_exons,
            mappability=mappability,
            blacklist=blacklist,
            simple_repeats=simple_repeats,
        ),
        genome=genome,
        path_style=path_style,
        template=template,
        dry_run=dry_run,
    )

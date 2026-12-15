"""``svs`` command: GRIDSS structural variant VCF -> Curator table.

Replaces the legacy ``gridss_svannotate.R``, ``generate_evidence_bam.py`` and
the GRIDSS path of ``generateIGVnavInput_SV.py``. Steps:

1. Read PASS breakend records and classify each event (:mod:`vcf2curator.utils.gridss`).
2. Optionally (``--bam``) drop events failing the SAME_START_READS filter and
   write an evidence BAM of the remaining events' supporting reads.
3. Annotate genes, CGC, the CURATOR flag and curation tags, then write the table.

Behavioural notes vs. the legacy scripts (intentional, flagged for review):

* INS ``SV_LENGTH`` is the number of inserted bases; legacy counted every letter
  in ALT, including the reference base and any ``chr`` prefix.
* ``CGC_ANN`` values are sorted; legacy joined a set, so the order varied.
* ``GENE_A``/``GENE_B`` list each overlapping gene once.
* The exon check spans the two breakends whichever comes first.
* The evidence BAM holds only reads of events written to the table (legacy took
  every record), each alignment once.
* svcaller/svaba inputs, ``.mut`` files and IGV colour types
  are dropped.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Annotated, Any

import pandas as pd
import pysam
import typer

from vcf2curator.annotations.cgc import load_cgc_by_symbol
from vcf2curator.annotations.curation import annotate_curate_tag, load_curation
from vcf2curator.annotations.intervals import (
    IntervalIndex,
    load_bed,
    near_any,
    overlapping_names,
    overlaps_any,
)
from vcf2curator.commands._shared import (
    DEFAULT_CANCER_TYPE,
    CancerTypeOpt,
    QuietOpt,
    VerboseOpt,
    fail,
)
from vcf2curator.curator.schema import SV_COLUMNS, VcfType
from vcf2curator.curator.writer import CuratorWriter, Row
from vcf2curator.dictionary import (
    PREFILL_MIN_SUPPORT,
    Build,
    Placement,
    Placer,
    SvMatcher,
    SvObservation,
    SvReading,
    read_release,
    sv_reading,
    withhold,
)
from vcf2curator.exceptions import InputValidationError, Vcf2CuratorError
from vcf2curator.logging_config import configure_logging, get_logger
from vcf2curator.resources.reference import (
    DEFAULT_CURATION,
    DEFAULT_EXONS,
    DEFAULT_GENES,
    default_label,
)
from vcf2curator.utils.evidence import (
    AlignmentsByName,
    collect_alignments,
    has_same_start_reads,
    write_evidence_bam,
)
from vcf2curator.utils.gridss import Breakend, SvType, parse_breakend, simple_type

logger = get_logger()

_VALID_CHROMS = frozenset([str(i) for i in range(1, 23)] + ["X", "Y"])


@dataclass(frozen=True)
class SvFilterConfig:
    """Tunable filter thresholds, all defaulting to the legacy behaviour.

    Attributes:
        germline_min_support: Germline events with fewer supporting reads are
            set to CURATOR=NO.
        target_padding: Distance (bp) around a target that still counts as on target.
        same_start_fraction: SAME_START_READS fails when one read signature
            reaches this share of the supporting reads.
        min_distinct_reads: SAME_START_READS fails below this many distinct
            read signatures.
    """

    germline_min_support: int = 40
    target_padding: int = 150
    same_start_fraction: float = 0.6
    min_distinct_reads: int = 3


@dataclass(frozen=True)
class SvAnnotations:
    """Annotation resources used to build SV rows.

    Attributes:
        genes: Gene intervals (BED name = gene symbol).
        exons: Exon intervals.
        cgc: Gene symbol -> CGC annotation.
        targets: Capture target intervals, or ``None`` for whole-genome data.
        curation: Curation table, or ``None`` when not supplied.
        placer: Places breakends on Dictionary genes, or ``None`` without a release.
        matcher: Matches events to Dictionary items, or ``None`` without a release.
    """

    genes: IntervalIndex
    exons: IntervalIndex
    cgc: dict[str, str]
    targets: IntervalIndex | None
    curation: pd.DataFrame | None
    placer: Placer | None = None
    matcher: SvMatcher | None = None


@dataclass(frozen=True)
class SvEvent:
    """One breakend record kept for output.

    Attributes:
        bnd: The parsed breakend and its partner.
        svtype: Simple event type.
        support: Supporting read count (INFO/VF).
        vaf: Variant allele frequency as written to the table.
        read_names: Supporting read names (INFO/BPNAMES), empty if absent.
        cipos: Confidence interval around this breakend (INFO/CIPOS), or ``None``.
        partner_cipos: Confidence interval around the partner breakend, from its
            mate record, or ``None``.
    """

    bnd: Breakend
    svtype: SvType
    support: int
    vaf: str
    read_names: tuple[str, ...]
    cipos: tuple[int, int] | None = None
    partner_cipos: tuple[int, int] | None = None


# -- reading ----------------------------------------------------------------


def _is_valid_chrom(chrom: str) -> bool:
    return chrom.removeprefix("chr") in _VALID_CHROMS


def _is_pass(record: pysam.VariantRecord) -> bool:
    keys = list(record.filter.keys())
    return not keys or keys == ["PASS"]


def _format_vaf(value: Any) -> str:
    """Render a VAF value (scalar or tuple), trimming float32 widening noise."""
    values = value if isinstance(value, tuple) else (value,)
    return ",".join(str(round(v, 4)) if isinstance(v, float) else str(v) for v in values)


def _check_header(vcf: pysam.VariantFile, vcftype: VcfType, need_read_names: bool) -> str:
    """Check the GRIDSS fields and return where the VAF is read: ``TAF`` or ``AF``.

    A somatic call set reads INFO/TAF. Without it, as in a tumour-only call set, it
    reads FORMAT/AF of its single sample, as a germline call set does.
    """
    required = ["EVENT", "VF"]
    if need_read_names:
        required.append("BPNAMES")
    missing = [key for key in required if key not in vcf.header.info]
    if missing:
        raise InputValidationError(
            f"GRIDSS VCF header is missing INFO fields {missing}; is this a GRIDSS VCF?"
        )
    if vcftype is VcfType.SOMATIC and "TAF" in vcf.header.info:
        return "TAF"
    if "AF" not in vcf.header.formats:
        if vcftype is VcfType.SOMATIC:
            raise InputValidationError(
                "Somatic GRIDSS VCF header has neither INFO/TAF nor FORMAT/AF."
            )
        raise InputValidationError("Germline GRIDSS VCF header is missing FORMAT/AF.")
    n_samples = len(vcf.header.samples)
    if vcftype is VcfType.SOMATIC and n_samples != 1:
        raise InputValidationError(
            "Somatic GRIDSS VCF without INFO/TAF must have one sample, whose FORMAT/AF "
            f"is read; it has {n_samples}."
        )
    return "AF"


def _vaf(record: pysam.VariantRecord, source: str) -> str:
    if source == "TAF":
        return _format_vaf(record.info["TAF"])
    return _format_vaf(record.samples[0]["AF"])


def read_events(vcf_path: str | Path, vcftype: VcfType, need_read_names: bool) -> list[SvEvent]:
    """Read the PASS events to report from a GRIDSS VCF.

    Keeps one record per EVENT, except translocations, where both breakend
    records are kept (one row per side). Single breakends and events touching a
    chromosome outside 1-22/X/Y (with or without ``chr``) are skipped.

    Args:
        vcf_path: GRIDSS VCF path.
        vcftype: Somatic or germline call set.
        need_read_names: Require INFO/BPNAMES (needed for the BAM steps).

    Raises:
        InputValidationError: If the VCF cannot be read or lacks GRIDSS fields.
    """
    try:
        vcf = pysam.VariantFile(str(vcf_path))
    except (OSError, ValueError) as exc:
        raise InputValidationError(f"Could not open VCF {vcf_path}: {exc}") from exc

    events: list[SvEvent] = []
    mates: list[str | None] = []
    cipos_by_id: dict[str, tuple[int, int]] = {}
    seen_events: set[str] = set()
    with vcf:
        vaf_source = _check_header(vcf, vcftype, need_read_names)
        has_cipos = "CIPOS" in vcf.header.info
        for record in vcf:
            cipos = _cipos(record) if has_cipos else None
            if cipos is not None and record.id is not None:
                cipos_by_id[record.id] = cipos
            if not _is_pass(record) or not record.alts or record.ref is None:
                continue
            bnd = parse_breakend(record.chrom, record.pos, record.ref, record.alts[0])
            if bnd is None:
                continue
            if not (_is_valid_chrom(bnd.chrom) and _is_valid_chrom(bnd.partner_chrom)):
                continue
            event_id = record.info.get("EVENT")
            if event_id is None:
                raise InputValidationError(
                    f"{record.chrom}:{record.pos} ({record.id}) has no INFO/EVENT"
                )
            svtype = simple_type(bnd)
            if event_id in seen_events:
                continue
            if svtype is not SvType.TRA:
                seen_events.add(event_id)
            read_names = record.info.get("BPNAMES", ())
            if need_read_names and not read_names:
                raise InputValidationError(
                    f"{record.chrom}:{record.pos} ({record.id}) has no INFO/BPNAMES"
                )
            events.append(
                SvEvent(
                    bnd=bnd,
                    svtype=svtype,
                    support=int(record.info["VF"]),
                    vaf=_vaf(record, vaf_source),
                    read_names=tuple(read_names),
                    cipos=cipos,
                )
            )
            mates.append(_mate_id(record))
    events = [
        replace(e, partner_cipos=cipos_by_id.get(m)) if m is not None else e
        for e, m in zip(events, mates, strict=True)
    ]
    logger.info("Read %d SV events from %s", len(events), vcf_path)
    return events


def _cipos(record: pysam.VariantRecord) -> tuple[int, int] | None:
    value = record.info.get("CIPOS")
    if value is None or len(value) != 2:
        return None
    return (int(value[0]), int(value[1]))


def _mate_id(record: pysam.VariantRecord) -> str | None:
    value = record.info.get("MATEID")
    if value is None:
        return None
    if isinstance(value, str):
        return value
    return str(value[0]) if len(value) else None


# -- annotation -------------------------------------------------------------


def _genes(annotations: SvAnnotations, chrom: str, start: int, end: int) -> str:
    names = overlapping_names(annotations.genes, chrom, start, end)
    return ",".join(names) if names else "NA"


def _gene_label(placements: list[Placement] | None, fallback: str) -> str:
    """Exon or intron of each gene holding the breakend, or ``fallback`` when none."""
    return "/".join(p.label for p in placements) if placements else fallback


_SV_TYPE = {
    SvType.DEL: "deletion",
    SvType.DUP: "duplication",
    SvType.INV: "inversion",
    SvType.INS: "insertion",
    SvType.TRA: "translocation",
}


def _reading(
    event: SvEvent,
    matcher: SvMatcher,
    vcftype: VcfType,
    in_release: tuple[bool, bool],
) -> SvReading:
    """The Dictionary's reading of an event after the provisional thresholds.

    A germline event never reads as a fusion.
    """
    bnd = event.bnd
    observation = SvObservation(
        obs_id="event",
        chr1=bnd.chrom,
        pos1=bnd.pos,
        chr2=bnd.partner_chrom,
        pos2=bnd.partner_pos,
        sv_type=_SV_TYPE[event.svtype],
        junction_observed=any(in_release) and vcftype is VcfType.SOMATIC,
        orient1=bnd.strand,
        orient2=bnd.partner_strand,
        cipos1=event.cipos,
        cipos2=event.partner_cipos,
    )
    length = abs(bnd.partner_pos - bnd.pos) if bnd.chrom == bnd.partner_chrom else None
    kept = withhold(
        matcher.match([observation]),
        sv_type=observation.sv_type,
        length=length,
        support=event.support,
        generic_windows=matcher.generic_windows,
    )
    return sv_reading(kept)


def _assessment(event: SvEvent, reading: SvReading, curator: str) -> str:
    """ASSESSMENT prefilled from the reading on CURATOR=YES events with enough support."""
    if curator != "YES" or event.support < PREFILL_MIN_SUPPORT:
        return ""
    return reading.assessment


def _cgc_annotations(cgc: dict[str, str], *gene_fields: str) -> list[str]:
    genes = {g for field in gene_fields for g in field.split(",")}
    return sorted({cgc[g] for g in genes if cgc.get(g)})


def _curate(
    annotations: SvAnnotations, genes_sorted: str, cancer_type: str, vcftype: VcfType
) -> str:
    if annotations.curation is None:
        return ""
    tags = [
        annotate_curate_tag(annotations.curation, cancer_type, gene, vcftype.value)
        for gene in genes_sorted.split(",")
    ]
    return ",".join(tag for tag in tags if tag)


def _curator_flag(
    event: SvEvent,
    coords: dict[str, Any],
    has_cgc: bool,
    annotations: SvAnnotations,
    vcftype: VcfType,
    filters: SvFilterConfig,
    in_release: bool | None = None,
) -> str:
    """Decide CURATOR: base rule, then germline support, then exon overlap.

    Base rule with ``in_release`` given: a breakend in a Dictionary gene and, on panel
    data, a breakend within the padding of a capture target (the panel's footprint).
    Without it: on panel data, a breakend near a target (a translocation) or a target
    within the event's span; on whole-genome data, either gene in the Cancer Gene Census.
    """
    chrom_a, chrom_b = coords["CHROM_A"], coords["CHROM_B"]
    start_a, end_a = coords["START_A"], coords["END_A"]
    start_b, end_b = coords["START_B"], coords["END_B"]
    pad = filters.target_padding

    if in_release is not None:
        on = in_release and (
            annotations.targets is None
            or near_any(annotations.targets, chrom_a, (start_a, end_a), pad)
            or near_any(annotations.targets, chrom_b, (start_b, end_b), pad)
        )
    elif annotations.targets is None:
        on = has_cgc
    elif event.svtype is SvType.TRA:
        on = near_any(annotations.targets, chrom_a, (start_a, end_a), pad) or near_any(
            annotations.targets, chrom_b, (start_b, end_b), pad
        )
    else:
        on = near_any(annotations.targets, chrom_a, (start_a, end_b), pad)

    if vcftype is VcfType.GERMLINE and event.support < filters.germline_min_support:
        on = False
    if on and event.svtype is not SvType.TRA:
        span_start, span_end = min(start_a, end_b), max(start_a, end_b)
        on = overlaps_any(annotations.exons, chrom_a, span_start, span_end)
    return "YES" if on else "NO"


def build_row(
    event: SvEvent,
    annotations: SvAnnotations,
    *,
    vcftype: VcfType,
    cancer_type: str,
    filters: SvFilterConfig,
) -> Row:
    """Build the Curator row for one event, using the legacy coordinate scheme."""
    bnd = event.bnd
    if event.svtype is SvType.TRA:
        start_a, end_a = bnd.pos, bnd.pos + 1
    else:
        start_a, end_a = bnd.pos - 1, bnd.pos
    start_b, end_b = bnd.partner_pos - 1, bnd.partner_pos
    coords: dict[str, Any] = {
        "CHROM_A": bnd.chrom,
        "START_A": start_a,
        "END_A": end_a,
        "CHROM_B": bnd.partner_chrom,
        "START_B": start_b,
        "END_B": end_b,
    }

    if event.svtype is SvType.INS:
        length: Any = len(bnd.inserted)
    elif bnd.chrom == bnd.partner_chrom:
        length = abs(end_b - start_a)
    else:
        length = "NA"

    gene_a = _genes(annotations, bnd.chrom, start_a, end_a)
    gene_b = _genes(annotations, bnd.partner_chrom, start_b, end_b)
    genes_sorted = ",".join(sorted([gene_a, gene_b]))
    row: dict[str, Any] = {
        **coords,
        "IGV_COORD": f"{bnd.chrom}:{bnd.pos} {bnd.partner_chrom}:{start_b}",
        "SVTYPE": event.svtype.value,
        "SV_LENGTH": length,
        "SUPPORT_READS": event.support,
        "VAF": event.vaf,
        "TOOL": "gridss",
        "SAMPLE": vcftype.value,
        "GENE_A": gene_a,
        "GENE_B": gene_b,
        "GENE_A-GENE_B-sorted": genes_sorted,
    }
    placed_a = placed_b = None
    if annotations.placer is not None:
        placed_a = annotations.placer.place(bnd.chrom, bnd.pos)
        placed_b = annotations.placer.place(bnd.partner_chrom, bnd.partner_pos)
        row["GENE_A"] = _gene_label(placed_a, gene_a)
        row["GENE_B"] = _gene_label(placed_b, gene_b)
    if annotations.matcher is None or placed_a is None or placed_b is None:
        cgc = _cgc_annotations(annotations.cgc, gene_a, gene_b)
        return {
            **row,
            "CGC_ANN": ",".join(cgc),
            "CURATOR": _curator_flag(event, coords, bool(cgc), annotations, vcftype, filters),
            "CURATE": _curate(annotations, genes_sorted, cancer_type, vcftype),
            "ASSESSMENT": "",
        }
    in_release = (
        any(p.placed_by == "release" for p in placed_a),
        any(p.placed_by == "release" for p in placed_b),
    )
    curator = _curator_flag(
        event, coords, False, annotations, vcftype, filters, in_release=any(in_release)
    )
    reading = _reading(event, annotations.matcher, vcftype, in_release)
    return {
        **row,
        "CGC_ANN": "",
        "CURATOR": curator,
        "CURATE": ",".join(reading.entries),
        "ASSESSMENT": _assessment(event, reading, curator),
    }


def _sort_key(row: Row) -> tuple[Any, ...]:
    return (
        row["GENE_A-GENE_B-sorted"],
        row["CHROM_A"],
        row["START_A"],
        row["CHROM_B"],
        row["START_B"],
    )


def drop_same_start_events(
    events: list[SvEvent], alignments: AlignmentsByName, filters: SvFilterConfig
) -> list[SvEvent]:
    """Remove events whose supporting reads fail the SAME_START_READS filter."""
    kept = [
        e
        for e in events
        if not has_same_start_reads(
            e.read_names,
            alignments,
            fraction=filters.same_start_fraction,
            min_distinct=filters.min_distinct_reads,
        )
    ]
    logger.info("SAME_START_READS removed %d of %d events", len(events) - len(kept), len(events))
    return kept


def build_rows(
    events: list[SvEvent],
    annotations: SvAnnotations,
    *,
    vcftype: VcfType,
    cancer_type: str,
    filters: SvFilterConfig,
) -> Iterator[Row]:
    """Yield Curator rows for ``events`` in legacy sort order."""
    rows = [
        build_row(e, annotations, vcftype=vcftype, cancer_type=cancer_type, filters=filters)
        for e in events
    ]
    yield from sorted(rows, key=_sort_key)


# -- CLI command -------------------------------------------------------------


def _check_options(
    targets: Path | None, wgs: bool, bam: Path | None, evidence: Path | None
) -> None:
    if (targets is None) == (not wgs):
        raise InputValidationError("Give exactly one of --targets (panel) or --wgs.")
    if evidence is not None and bam is None:
        raise InputValidationError("--evidence-bam requires --bam.")


def svs(
    input_file: Annotated[
        Path,
        typer.Option("--input", "-i", exists=True, dir_okay=False, help="GRIDSS SV VCF."),
    ],
    output: Annotated[Path, typer.Option("--output", "-o", help="Destination Curator TSV.")],
    vcftype: Annotated[VcfType, typer.Option("--vcftype", help="Call set type.")],
    genes: Annotated[
        Path,
        typer.Option(
            "--genes",
            exists=True,
            dir_okay=False,
            help="Genes BED (chrom, start, end, symbol).",
            show_default=default_label("genes"),
        ),
    ] = DEFAULT_GENES,
    exons: Annotated[
        Path,
        typer.Option(
            "--exons",
            exists=True,
            dir_okay=False,
            help="Exons BED.",
            show_default=default_label("exons"),
        ),
    ] = DEFAULT_EXONS,
    cgc: Annotated[
        Path | None,
        typer.Option(
            "--cgc",
            exists=True,
            dir_okay=False,
            help="Cancer Gene Census TSV (not bundled; CGC_ANN is blank without it).",
        ),
    ] = None,
    targets: Annotated[
        Path | None,
        typer.Option(
            "--targets",
            exists=True,
            dir_okay=False,
            help="Capture targets BED (panel data); CURATOR needs a breakend near a target.",
        ),
    ] = None,
    wgs: Annotated[
        bool,
        typer.Option(
            "--wgs",
            help="Whole-genome data: CURATOR uses CGC genes (Dictionary genes with --dictionary).",
        ),
    ] = False,
    curation: Annotated[
        Path,
        typer.Option(
            "--curation-ann",
            exists=True,
            dir_okay=False,
            help="Curation annotation CSV.",
            show_default=default_label("curation"),
        ),
    ] = DEFAULT_CURATION,
    cancer_type: CancerTypeOpt = DEFAULT_CANCER_TYPE,
    bam: Annotated[
        Path | None,
        typer.Option(
            "--bam",
            exists=True,
            dir_okay=False,
            help="BAM the SVs were called from; enables the SAME_START_READS filter.",
        ),
    ] = None,
    evidence_bam: Annotated[
        Path | None,
        typer.Option("--evidence-bam", help="Write supporting reads to this BAM (needs --bam)."),
    ] = None,
    same_start_fraction: Annotated[
        float,
        typer.Option("--same-start-fraction", help="SAME_START_READS: max share of one signature."),
    ] = 0.6,
    min_distinct_reads: Annotated[
        int,
        typer.Option("--min-distinct-reads", help="SAME_START_READS: min distinct signatures."),
    ] = 3,
    germline_min_support: Annotated[
        int,
        typer.Option("--germline-min-support", help="Germline: min supporting reads for CURATOR."),
    ] = 40,
    target_padding: Annotated[
        int, typer.Option("--target-padding", help="Bases around targets counted as on target.")
    ] = 150,
    dictionary: Annotated[
        Path | None,
        typer.Option(
            "--dictionary",
            exists=True,
            file_okay=False,
            help=(
                "Dictionary release: GENE_A/GENE_B name the exon or intron of each gene, "
                "also outside release genes when the release carries partner gene tables."
            ),
        ),
    ] = None,
    build: Annotated[
        Build, typer.Option("--build", help="Genome build of the VCF, for --dictionary.")
    ] = Build.HG19,
    dry_run: Annotated[
        bool, typer.Option("--dry-run", help="Parse and report counts without writing output.")
    ] = False,
    verbose: VerboseOpt = False,
    quiet: QuietOpt = False,
) -> None:
    """Convert a GRIDSS structural variant VCF into a Curator table."""
    logger = configure_logging(verbose=verbose, quiet=quiet)
    if wgs and cgc is None:
        logger.warning("--wgs without --cgc: CURATOR needs a CGC gene, so every event is NO.")
    filters = SvFilterConfig(
        germline_min_support=germline_min_support,
        target_padding=target_padding,
        same_start_fraction=same_start_fraction,
        min_distinct_reads=min_distinct_reads,
    )

    try:
        _check_options(targets, wgs, bam, evidence_bam)
        placer = None
        matcher = None
        if dictionary is not None:
            release = read_release(dictionary)
            placer = Placer(release, build)
            matcher = SvMatcher(release, placer)
            logger.info("Dictionary release %s, build %s", release.version, build.value)
            if release.partners is None:
                logger.warning(
                    "Release %s carries no partner gene tables: breakends outside its genes "
                    "are not placed.",
                    release.version,
                )
        annotations = SvAnnotations(
            genes=load_bed(genes, require_name=True),
            exons=load_bed(exons),
            cgc=load_cgc_by_symbol(cgc) if cgc else {},
            targets=load_bed(targets) if targets else None,
            curation=load_curation(curation),
            placer=placer,
            matcher=matcher,
        )
        events = read_events(input_file, vcftype, need_read_names=bam is not None)
        alignments: AlignmentsByName = {}
        if bam is not None:
            wanted = {name for e in events for name in e.read_names}
            alignments = collect_alignments(bam, wanted)
            events = drop_same_start_events(events, alignments, filters)
        rows = build_rows(
            events,
            annotations,
            vcftype=vcftype,
            cancer_type=cancer_type,
            filters=filters,
        )

        if dry_run:
            count = sum(1 for _ in rows)
            logger.info("Dry run: %d rows would be written to %s", count, output)
            typer.echo(f"[dry-run] {count} rows")
            return
        count = CuratorWriter(SV_COLUMNS).write(rows, output)
        typer.echo(f"Wrote {count} rows to {output}")
        if bam is not None and evidence_bam is not None:
            names = {name for e in events for name in e.read_names}
            write_evidence_bam(bam, alignments, names, evidence_bam)
            typer.echo(f"Wrote evidence BAM {evidence_bam}")
    except Vcf2CuratorError as exc:
        fail(exc)

"""Annotate a Jumble copy-number segment table (``.cns``) for the Curator.

Every column and every value of the input is written back unchanged; only ``curate``
is filled (replaced when present, appended last otherwise). Without a Dictionary
release, ``curate`` lists the curation table's comments for the genes in the ``gene``
column, as the pipelines' ``annotate_cnvs.py`` does. With ``--dictionary``, ``curate``
lists the genes a curator may review on the segment: amplification candidates above
log2 0, homozygous-deletion candidates below (see :mod:`vcf2curator.dictionary.cn_readings`).
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import Annotated

import pandas as pd
import typer

from vcf2curator.annotations.curation import annotate_curate_tag, load_curation
from vcf2curator.commands._shared import QuietOpt, VerboseOpt, fail
from vcf2curator.curator.schema import VcfType
from vcf2curator.dictionary import Build, read_release
from vcf2curator.dictionary.cn_match import SegmentMatcher
from vcf2curator.dictionary.cn_readings import cn_reading
from vcf2curator.exceptions import InputValidationError, Vcf2CuratorError
from vcf2curator.logging_config import configure_logging, get_logger
from vcf2curator.resources.reference import DEFAULT_CURATION, default_label

logger = get_logger()

REQUIRED = ("chromosome", "start", "end", "log2")
CURATE = "curate"


@dataclass(frozen=True)
class CnsTable:
    """A segment table read as text.

    Attributes:
        header: Column names in file order.
        rows: One list of values per segment, in file order.
    """

    header: list[str]
    rows: list[list[str]]

    def column(self, name: str) -> list[str]:
        """Values of one column."""
        i = self.header.index(name)
        return [r[i] for r in self.rows]


def read_cns(path: str | Path) -> CnsTable:
    """Read a ``.cns`` table as text, every column kept.

    Raises:
        InputValidationError: If the file is empty, a row has the wrong number of fields,
            or a required column is missing.
    """
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if not lines:
        raise InputValidationError(f"{path}: empty segment table.")
    header = lines[0].split("\t")
    missing = [c for c in REQUIRED if c not in header]
    if missing:
        raise InputValidationError(f"{path}: missing column(s) {', '.join(missing)}.")
    rows = []
    for n, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(header):
            raise InputValidationError(
                f"{path}: line {n} has {len(fields)} fields, the header {len(header)}."
            )
        rows.append(fields)
    return CnsTable(header, rows)


def _float(value: str) -> float | None:
    try:
        return float(value)
    except ValueError:
        return None


def _int(value: str) -> int | None:
    v = _float(value)
    return None if v is None else int(v)


def dictionary_curate(table: CnsTable, matcher: SegmentMatcher) -> list[str]:
    """The amplification or homozygous-deletion candidates of each segment."""
    out = []
    chroms, starts, ends, log2s = (table.column(c) for c in REQUIRED)
    for chrom, start, end, log2 in zip(chroms, starts, ends, log2s, strict=True):
        a, z = _int(start), _int(end)
        out.append("" if a is None or z is None else cn_reading(matcher, chrom, a, z, _float(log2)))
    return out


def curation_curate(
    table: CnsTable, curation: pd.DataFrame, project: str, vcftype: VcfType
) -> list[str]:
    """The curation table's comments for the genes of each segment's ``gene`` column."""
    if "gene" not in table.header:
        return [""] * len(table.rows)
    out = []
    for genes in table.column("gene"):
        tags = [
            annotate_curate_tag(curation, project, g, vcftype.value)
            for g in genes.split(",")
            if g and g != "-"
        ]
        out.append(",".join(t for t in tags if t))
    return out


def with_curate(table: CnsTable, curate: list[str]) -> Iterator[str]:
    """The table's lines with ``curate`` filled."""
    if CURATE in table.header:
        i = table.header.index(CURATE)
        yield "\t".join(table.header)
        for row, value in zip(table.rows, curate, strict=True):
            yield "\t".join([*row[:i], value, *row[i + 1 :]])
    else:
        yield "\t".join([*table.header, CURATE])
        for row, value in zip(table.rows, curate, strict=True):
            yield "\t".join([*row, value])


def cnvs(
    input_file: Annotated[
        Path,
        typer.Option("--input", "-i", exists=True, dir_okay=False, help="Jumble .cns table."),
    ],
    output: Annotated[Path, typer.Option("--output", "-o", help="Destination Curator TSV.")],
    vcftype: Annotated[
        VcfType, typer.Option("--vcftype", help="Segment set type, for the curation table.")
    ] = VcfType.SOMATIC,
    project: Annotated[
        str, typer.Option("--project", help="Project prefix used for curation lookups.")
    ] = "PANCANCER",
    curation: Annotated[
        Path,
        typer.Option(
            "--curation-ann",
            exists=True,
            dir_okay=False,
            help="Curation annotation CSV (without --dictionary).",
            show_default=default_label("curation"),
        ),
    ] = DEFAULT_CURATION,
    dictionary: Annotated[
        Path | None,
        typer.Option(
            "--dictionary",
            exists=True,
            file_okay=False,
            help="Dictionary release: curate lists the items each segment matches.",
        ),
    ] = None,
    build: Annotated[
        Build, typer.Option("--build", help="Genome build of the segments, for --dictionary.")
    ] = Build.HG19,
    dry_run: Annotated[
        bool, typer.Option("--dry-run", help="Parse and report counts without writing output.")
    ] = False,
    verbose: VerboseOpt = False,
    quiet: QuietOpt = False,
) -> None:
    """Fill the curate column of a Jumble copy-number segment table."""
    configure_logging(verbose=verbose, quiet=quiet)
    try:
        table = read_cns(input_file)
        if dictionary is not None:
            release = read_release(dictionary)
            logger.info("Dictionary release %s, build %s", release.version, build.value)
            curate = dictionary_curate(table, SegmentMatcher(release, build))
        else:
            curate = curation_curate(table, load_curation(curation), project, vcftype)
        filled = sum(1 for c in curate if c)
        if dry_run:
            typer.echo(f"[dry-run] {len(table.rows)} segments, {filled} with curate")
            return
        output.write_text("\n".join(with_curate(table, curate)) + "\n", encoding="utf-8")
        typer.echo(f"Wrote {len(table.rows)} segments ({filled} with curate) to {output}")
    except Vcf2CuratorError as exc:
        fail(exc)

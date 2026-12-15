"""Place breakends on genes: exon or intron number of a gene's transcript.

A breakend is placed on every gene of the Dictionary release whose locus holds it,
numbered on the gene's declared transcript. With the partner gene tables, a
breakend in no release gene is placed the same way on the partner tables, which
hold one transcript for every protein-coding gene. On hg19 an exon or intron
without a declared number, and every exon and intron of a partner gene whose
GRCh37 transcript differs from its hg38 transcript in exon count or in the coding
length of any exon, carries its model number with an ``m`` prefix.
"""

from __future__ import annotations

from bisect import bisect_right
from collections.abc import Iterable, Sequence
from dataclasses import dataclass, field
from enum import StrEnum

import pandas as pd

from vcf2curator.dictionary.release import PartnerModels, Release


class Build(StrEnum):
    """Genome build."""

    HG19 = "hg19"
    HG38 = "hg38"


_DECLARED_ROLE = {Build.HG19: "grch37_model", Build.HG38: "mane_select"}


@dataclass(frozen=True)
class Placement:
    """One gene holding a breakend.

    Attributes:
        symbol: Gene symbol.
        hgnc_id: HGNC identifier.
        kind: ``ex``, ``int``, or empty when the breakend lies in the locus but in
            no exon or intron of the transcript.
        number: Exon or intron number (``m<n>`` for a model number), or empty.
        phase: Intron phase, or empty.
        label: ``SYMBOL ex<n>``, ``SYMBOL int<n>`` or ``SYMBOL``.
        placed_by: ``release`` or ``partner_model``.
    """

    symbol: str
    hgnc_id: str
    kind: str
    number: str
    phase: str
    label: str
    placed_by: str


@dataclass(frozen=True)
class _Row:
    order: int
    start: int
    end: int
    values: dict[str, str]


@dataclass
class _Index:
    """Intervals of one table per chromosome, for position lookup in table order."""

    starts: dict[str, list[int]] = field(default_factory=dict)
    rows: dict[str, list[_Row]] = field(default_factory=dict)
    max_end: dict[str, list[int]] = field(default_factory=dict)

    @classmethod
    def build(cls, table: pd.DataFrame, keep: Sequence[str]) -> _Index:
        index = cls()
        by_chrom: dict[str, list[_Row]] = {}
        for order, rec in enumerate(table.to_dict("records")):
            start, end = _int(rec["start"]), _int(rec["end"])
            if start is None or end is None or start > end:
                continue
            chrom = norm_chrom(str(rec["chr"]))
            values = {k: str(rec.get(k, "")) for k in keep}
            by_chrom.setdefault(chrom, []).append(_Row(order, start, end, values))
        for chrom, rows in by_chrom.items():
            rows.sort(key=lambda r: (r.start, r.order))
            running = 0
            ends = []
            for r in rows:
                running = max(running, r.end)
                ends.append(running)
            index.starts[chrom] = [r.start for r in rows]
            index.rows[chrom] = rows
            index.max_end[chrom] = ends
        return index

    def symbols(self) -> set[str]:
        """Symbols of every indexed row."""
        return {r.values["symbol"] for rows in self.rows.values() for r in rows}

    def holding(self, chrom: str, pos: int) -> list[_Row]:
        """Rows whose interval holds ``pos``, in table order."""
        rows = self.rows.get(chrom)
        if not rows:
            return []
        hits = []
        i = bisect_right(self.starts[chrom], pos) - 1
        while i >= 0 and self.max_end[chrom][i] >= pos:
            if rows[i].end >= pos:
                hits.append(rows[i])
            i -= 1
        return sorted(hits, key=lambda r: r.order)

    def overlapping(self, chrom: str, lo: int, hi: int) -> list[_Row]:
        """Rows whose interval overlaps ``lo``..``hi`` (inclusive), in table order."""
        rows = self.rows.get(chrom)
        if not rows:
            return []
        hits = []
        i = bisect_right(self.starts[chrom], hi) - 1
        while i >= 0 and self.max_end[chrom][i] >= lo:
            if rows[i].end >= lo:
                hits.append(rows[i])
            i -= 1
        return sorted(hits, key=lambda r: r.order)


@dataclass(frozen=True)
class GeneSpan:
    """Per gene: strand, first exon of its transcript, and the span of its coding exons.

    Attributes:
        strand: ``+`` or ``-``, or empty.
        first_exon: Bounds of the lowest-numbered exon, or ``None``.
        coding: Lowest start and highest end of the exons carrying coding sequence, or ``None``.
    """

    strand: str
    first_exon: tuple[int, int] | None
    coding: tuple[int, int] | None


@dataclass
class PlacementTables:
    """Gene loci, exons and introns of one gene set on one build, indexed by position.

    Attributes:
        loci: Gene loci.
        exons: Exons of each gene's transcript.
        introns: Introns of each gene's transcript, with phase.
        genes: Strand, first exon and coding span per gene.
    """

    loci: _Index
    exons: _Index
    introns: _Index
    genes: dict[str, GeneSpan]


def norm_chrom(chrom: str) -> str:
    """Contig name without a ``chr`` prefix."""
    return chrom.removeprefix("chr")


def _int(value: object) -> int | None:
    try:
        return int(str(value))
    except ValueError:
        return None


def _gene_spans(loci: pd.DataFrame, exons: pd.DataFrame) -> dict[str, GeneSpan]:
    """Strand from each gene's first valid locus row; first exon and coding span from its exons.

    ``exons`` has ``symbol``, ``start``, ``end``, ``exon_number`` and ``coding``.
    """
    strand: dict[str, str] = {}
    for rec in loci.to_dict("records"):
        start, end = _int(rec["start"]), _int(rec["end"])
        if start is not None and end is not None and start <= end:
            strand.setdefault(str(rec["symbol"]), str(rec.get("strand", "")))
    first: dict[str, tuple[int, int, int]] = {}
    coding: dict[str, tuple[int, int]] = {}
    for rec in exons.to_dict("records"):
        start, end = _int(rec["start"]), _int(rec["end"])
        if start is None or end is None or start > end:
            continue
        symbol = str(rec["symbol"])
        number = _int(rec["exon_number"])
        if number is not None and (symbol not in first or number < first[symbol][0]):
            first[symbol] = (number, start, end)
        if rec.get("coding", "") != "no":
            lo, hi = coding.get(symbol, (start, end))
            coding[symbol] = (min(lo, start), max(hi, end))
    return {
        symbol: GeneSpan(
            strand=st,
            first_exon=(first[symbol][1], first[symbol][2]) if symbol in first else None,
            coding=coding.get(symbol),
        )
        for symbol, st in strand.items()
    }


def declared_exons(release: Release, build: Build) -> pd.DataFrame:
    """Exons of each gene's declared transcript on a build."""
    exons = release.table(f"exons_{build}")
    return exons[exons["transcript_role"] == _DECLARED_ROLE[build]]


def _with_upstream(loci: pd.DataFrame) -> pd.DataFrame:
    """Loci extended by the stretch 5' of them, where the table states one.

    A locus is one transcript's exon span; the upstream exons and introns of longer
    isoforms lie outside it. A table without the upstream columns is returned as it is.
    """
    if not {"upstream_start", "upstream_end"} <= set(loci.columns):
        return loci
    starts, ends = [], []
    for rec in loci.to_dict("records"):
        bounds = [_int(rec[c]) for c in ("start", "end", "upstream_start", "upstream_end")]
        known = [b for b in bounds if b is not None]
        whole = len(known) == len(bounds)
        starts.append(str(min(known[0], known[2])) if whole else str(rec["start"]))
        ends.append(str(max(known[1], known[3])) if whole else str(rec["end"]))
    return loci.assign(start=starts, end=ends)


def _release_tables(release: Release, build: Build) -> PlacementTables:
    loci = _with_upstream(release.table(f"gene_loci_{build}"))
    exons = declared_exons(release, build)
    introns = release.table(f"introns_{build}")
    introns = introns[introns["transcript_role"] == _DECLARED_ROLE[build]]
    return PlacementTables(
        loci=_Index.build(loci, ("symbol", "hgnc_id")),
        exons=_Index.build(exons, ("symbol", "exon_number", "model_exon_number")),
        introns=_Index.build(introns, ("symbol", "intron_number", "model_intron_number", "phase")),
        genes=_gene_spans(loci, exons),
    )


def _coding_signature(exons: pd.DataFrame) -> dict[str, str]:
    """Per gene: exon count and the coding length of each exon in exon order."""
    signature: dict[str, str] = {}
    for symbol, group in exons.groupby("symbol", sort=False):
        ordered = group.assign(_n=group["exon"].astype(int)).sort_values("_n")
        lengths = [
            str(int(e) - int(s)) if s != "" else "-1"
            for s, e in zip(ordered["cds_start"], ordered["cds_end"], strict=True)
        ]
        signature[str(symbol)] = f"{len(ordered)}|{','.join(lengths)}"
    return signature


_PARTNER_EXON_COLUMNS = (
    "symbol",
    "chr",
    "start",
    "end",
    "exon_number",
    "model_exon_number",
    "own_number",
    "coding",
)
_PARTNER_INTRON_COLUMNS = (
    "symbol",
    "chr",
    "start",
    "end",
    "intron_number",
    "model_intron_number",
    "phase",
)


def _partner_tables(
    partners: PartnerModels, build: Build, exclude: Iterable[str]
) -> PlacementTables:
    excluded = set(exclude)
    genes = partners.tables[f"genes_{build}"]
    genes = genes[~genes["symbol"].isin(excluded)]
    exons = partners.tables[f"exons_{build}"]
    exons = exons[exons["symbol"].isin(set(genes["symbol"]))]
    own: set[str] = set()
    if build is Build.HG19:
        s19 = _coding_signature(exons)
        s38 = _coding_signature(partners.tables["exons_hg38"])
        own = {g for g, sig in s19.items() if s38.get(g) != sig}
    chrom_of = dict(zip(genes["symbol"], genes["chr"], strict=True))
    exon_rows = []
    intron_rows = []
    for symbol, group in exons.groupby("symbol", sort=True):
        ordered = group.assign(_n=group["exon"].astype(int)).sort_values("_n").to_dict("records")
        modelled = symbol in own
        chrom = chrom_of[str(symbol)]
        for e in ordered:
            exon_rows.append(
                {
                    "symbol": symbol,
                    "chr": chrom,
                    "start": e["start"],
                    "end": e["end"],
                    "exon_number": "" if modelled else e["exon"],
                    "model_exon_number": e["exon"] if modelled else "",
                    "own_number": e["exon"],
                    "coding": "yes" if e["cds_start"] != "" else "no",
                }
            )
        for a, z in zip(ordered, ordered[1:], strict=False):
            coding_gap = a["cds_end"] != "" and z["cds_start"] != ""
            intron_rows.append(
                {
                    "symbol": symbol,
                    "chr": chrom,
                    "start": str(min(int(a["end"]), int(z["end"])) + 1),
                    "end": str(max(int(a["start"]), int(z["start"])) - 1),
                    "intron_number": "" if modelled else a["exon"],
                    "model_intron_number": a["exon"] if modelled else "",
                    "phase": str(int(a["cds_end"]) % 3) if coding_gap else "",
                }
            )
    exon_table = pd.DataFrame(exon_rows, columns=list(_PARTNER_EXON_COLUMNS))
    intron_table = pd.DataFrame(intron_rows, columns=list(_PARTNER_INTRON_COLUMNS))
    return PlacementTables(
        loci=_Index.build(genes, ("symbol", "hgnc_id")),
        exons=_Index.build(exon_table, ("symbol", "exon_number", "model_exon_number")),
        introns=_Index.build(
            intron_table, ("symbol", "intron_number", "model_intron_number", "phase")
        ),
        # The first exon and the coding span follow the transcript's own exon numbers.
        genes=_gene_spans(genes, exon_table.assign(exon_number=exon_table["own_number"])),
    )


def place_on(tables: PlacementTables, chrom: str, pos: int, placed_by: str) -> list[Placement]:
    """Every gene of ``tables`` whose locus, or the stretch 5' of it, holds the position."""
    loci = tables.loci.holding(chrom, pos)
    if not loci:
        return []
    exon_of: dict[str, dict[str, str]] = {}
    for r in tables.exons.holding(chrom, pos):
        exon_of.setdefault(r.values["symbol"], r.values)
    intron_of: dict[str, dict[str, str]] = {}
    for r in tables.introns.holding(chrom, pos):
        intron_of.setdefault(r.values["symbol"], r.values)
    hgnc_of: dict[str, str] = {}
    for r in loci:
        hgnc_of.setdefault(r.values["symbol"], r.values["hgnc_id"])
    out = []
    for r in loci:
        symbol = r.values["symbol"]
        exon = exon_of.get(symbol)
        intron = intron_of.get(symbol)
        if exon is not None:
            kind = "ex"
            number = exon["exon_number"] or f"m{exon['model_exon_number']}"
            phase = ""
        elif intron is not None:
            kind = "int"
            number = intron["intron_number"] or f"m{intron['model_intron_number']}"
            phase = intron["phase"]
        else:
            kind, number, phase = "", "", ""
        label = f"{symbol} {kind}{number}" if kind else symbol
        out.append(Placement(symbol, hgnc_of[symbol], kind, number, phase, label, placed_by))
    return out


class Placer:
    """Places breakends on one build, on the release's genes and then the partner tables.

    Args:
        release: The Dictionary release.
        build: Genome build.
        partners: The partner gene tables; by default those the release carries. With
            neither, breakends are placed on release genes only.
    """

    def __init__(
        self, release: Release, build: Build, partners: PartnerModels | None = None
    ) -> None:
        self.build = build
        self.release_tables = _release_tables(release, build)
        self.partner_tables: PlacementTables | None = None
        if partners is None:
            partners = release.partners
        if partners is not None:
            # A release gene without coordinates on this build is placed on the partner tables.
            self.partner_tables = _partner_tables(
                partners, build, self.release_tables.loci.symbols()
            )

    def place(self, chrom: str, pos: int) -> list[Placement]:
        """Genes holding a breakend, release genes first; partner genes only when none."""
        c = norm_chrom(chrom)
        found = place_on(self.release_tables, c, pos, "release")
        if not found and self.partner_tables is not None:
            found = place_on(self.partner_tables, c, pos, "partner_model")
        return found

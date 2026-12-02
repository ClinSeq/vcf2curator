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
            chrom = norm_chrom(rec["chr"])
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


@dataclass
class _Tables:
    loci: _Index
    exons: _Index
    introns: _Index


def norm_chrom(chrom: str) -> str:
    """Contig name without a ``chr`` prefix."""
    return chrom.removeprefix("chr")


def _int(value: object) -> int | None:
    try:
        return int(str(value))
    except ValueError:
        return None


def _release_tables(release: Release, build: Build) -> _Tables:
    role = _DECLARED_ROLE[build]
    exons = release.table(f"exons_{build}")
    introns = release.table(f"introns_{build}")
    exons = exons[exons["transcript_role"] == role]
    introns = introns[introns["transcript_role"] == role]
    return _Tables(
        loci=_Index.build(release.table(f"gene_loci_{build}"), ("symbol", "hgnc_id")),
        exons=_Index.build(exons, ("symbol", "exon_number", "model_exon_number")),
        introns=_Index.build(introns, ("symbol", "intron_number", "model_intron_number", "phase")),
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


def _partner_tables(partners: PartnerModels, build: Build, exclude: Iterable[str]) -> _Tables:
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
        for e in ordered:
            exon_rows.append(
                {
                    "symbol": symbol,
                    "chr": chrom_of[str(symbol)],
                    "start": e["start"],
                    "end": e["end"],
                    "exon_number": "" if modelled else e["exon"],
                    "model_exon_number": e["exon"] if modelled else "",
                }
            )
        for a, z in zip(ordered, ordered[1:], strict=False):
            phase = (
                str(int(a["cds_end"]) % 3) if a["cds_end"] != "" and z["cds_start"] != "" else ""
            )
            intron_rows.append(
                {
                    "symbol": symbol,
                    "chr": chrom_of[str(symbol)],
                    "start": str(min(int(a["end"]), int(z["end"])) + 1),
                    "end": str(max(int(a["start"]), int(z["start"])) - 1),
                    "intron_number": "" if modelled else a["exon"],
                    "model_intron_number": a["exon"] if modelled else "",
                    "phase": phase,
                }
            )
    return _Tables(
        loci=_Index.build(genes, ("symbol", "hgnc_id")),
        exons=_Index.build(
            pd.DataFrame(
                exon_rows,
                columns=["symbol", "chr", "start", "end", "exon_number", "model_exon_number"],
            ),
            ("symbol", "exon_number", "model_exon_number"),
        ),
        introns=_Index.build(
            pd.DataFrame(
                intron_rows,
                columns=[
                    "symbol",
                    "chr",
                    "start",
                    "end",
                    "intron_number",
                    "model_intron_number",
                    "phase",
                ],
            ),
            ("symbol", "intron_number", "model_intron_number", "phase"),
        ),
    )


def _place(tables: _Tables, chrom: str, pos: int, placed_by: str) -> list[Placement]:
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
        partners: The partner gene tables, or ``None`` to place on release genes only.
    """

    def __init__(
        self, release: Release, build: Build, partners: PartnerModels | None = None
    ) -> None:
        self.build = build
        self._release = _release_tables(release, build)
        self._partners: _Tables | None = None
        if partners is not None:
            # A release gene without coordinates on this build is placed on the partner tables.
            self._partners = _partner_tables(partners, build, self._release.loci.symbols())

    def place(self, chrom: str, pos: int) -> list[Placement]:
        """Genes holding a breakend, release genes first; partner genes only when none."""
        c = norm_chrom(chrom)
        found = _place(self._release, c, pos, "release")
        if not found and self._partners is not None:
            found = _place(self._partners, c, pos, "partner_model")
        return found

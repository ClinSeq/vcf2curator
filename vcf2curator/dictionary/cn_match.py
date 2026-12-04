"""Match copy-number segments to Dictionary items.

A port of the Dictionary client's segment matching (client 0.6.5): copy-number items of
genes whose exons the segment overlaps; loss-of-function items when a loss reaches exons
of the item's transcript; intragenic-deletion items when a loss covers the named exons and
neither neighbouring exon; region items by overlap, except arm rows (they match an
arm-level call only). A segment carries one event; the caller's thresholds are not
applied here.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from vcf2curator.dictionary.placement import Build, _Index, norm_chrom
from vcf2curator.dictionary.release import Release
from vcf2curator.dictionary.sv_match import _records

GAIN_EVENTS = ("amplification", "gain")
LOSS_EVENTS = ("loss", "deletion", "homozygous_deletion")
_LOF_TERM = {
    "homozygous_deletion": "homozygous_deletion",
    "loss": "deletion",
    "deletion": "deletion",
}


@dataclass(frozen=True)
class CnSegment:
    """One copy-number segment with one event.

    Attributes:
        obs_id: The segment's identifier.
        chrom: Chromosome, with or without ``chr``.
        start: First base.
        end: Last base.
        event: ``amplification``, ``gain``, ``loss``, ``deletion`` or ``homozygous_deletion``.
    """

    obs_id: str
    chrom: str
    start: int
    end: int
    event: str


@dataclass(frozen=True)
class CnMatch:
    """One Dictionary item a segment matched.

    Attributes:
        obs_id: The segment.
        matched_table: ``cnv``, ``lof``, ``svs`` or ``regions``.
        item_id: The item.
        clause: The rule that matched.
        entry: The item's reading, e.g. ``ERBB2 amplification``.
        symbol: The item's gene, or the region's name for a region item.
        position: First base of the item's first exon (or of the region) the segment
            overlaps, for ordering.
    """

    obs_id: str
    matched_table: str
    item_id: str
    clause: str
    entry: str
    symbol: str = ""
    position: int = 0


def events_for_log2(log2: float | None) -> tuple[str, ...]:
    """Events a segment is matched for, from the sign of its log2 ratio."""
    if log2 is None or log2 == 0:
        return ()
    return GAIN_EVENTS if log2 > 0 else LOSS_EVENTS


def _num(value: object) -> int | None:
    try:
        return int(float(str(value)))
    except ValueError:
        return None


def _region_entry(name: str, event: str) -> str:
    return name if event in name else f"{name} {event}"


class SegmentMatcher:
    """Matches copy-number segments on one build.

    Args:
        release: The Dictionary release.
        build: Genome build of the segments.
    """

    def __init__(self, release: Release, build: Build) -> None:
        exons = release.table(f"exons_{build}")
        self._exons = _Index.build(
            exons, ("symbol", "transcript_id", "refseq_equivalent", "exon_number")
        )
        self._cnv: dict[tuple[str, str], list[str]] = {}
        for it in _records(release.table("cnv")):
            self._cnv.setdefault((it["symbol"], it["event"]), []).append(it["item_id"])
        self._lof: dict[str, list[dict[str, str]]] = {}
        for it in _records(release.table("lof_items")):
            self._lof.setdefault(it["symbol"], []).append(it)
        self._deletions = [
            it
            for it in _records(release.table(f"sv_intervals_{build}"))
            if it["sv_class"] == "intragenic_deletion"
        ]
        exon_rows = _records(exons)
        self._neighbours = {
            it["item_id"]: self._neighbour_exons(exon_rows, it) for it in self._deletions
        }
        self._named = {it["item_id"]: self._named_exons(exon_rows, it) for it in self._deletions}
        prefix = "hg19" if build is Build.HG19 else "hg38"
        self._regions = [
            {
                "item_id": r["item_id"],
                "name": r["name"],
                "event": r["event"],
                "chr": norm_chrom(r[f"{prefix}_chr"]),
                "start": r[f"{prefix}_start"],
                "end": r[f"{prefix}_end"],
            }
            for r in _records(release.table("regions"))
            if r["type"] != "arm"
        ]

    @staticmethod
    def _neighbour_exons(exons: list[dict[str, str]], it: dict[str, str]) -> list[tuple[int, int]]:
        """Exons just outside an intragenic deletion's named exons, on its transcript."""
        nums = [n for n in (_num(x) for x in it["event_exons"].split("-")) if n is not None]
        if not nums:
            return []
        wanted = {str(min(nums) - 1), str(max(nums) + 1)}
        out = []
        for e in exons:
            same_tx = e["transcript_id"] == it["transcript_id"] or (
                e["refseq_equivalent"] == it["refseq_equivalent"]
            )
            s, t = _num(e["start"]), _num(e["end"])
            if e["symbol"] == it["symbol"] and same_tx and e["exon_number"] in wanted:
                if s is not None and t is not None:
                    out.append((s, t))
        return out

    @staticmethod
    def _named_exons(exons: list[dict[str, str]], it: dict[str, str]) -> list[tuple[int, int]]:
        """The exons an intragenic deletion names, on its transcript."""
        nums = [n for n in (_num(x) for x in it["event_exons"].split("-")) if n is not None]
        if not nums:
            return []
        wanted = {str(n) for n in range(min(nums), max(nums) + 1)}
        out = []
        for e in exons:
            same_tx = e["transcript_id"] == it["transcript_id"] or (
                e["refseq_equivalent"] == it["refseq_equivalent"]
            )
            s, t = _num(e["start"]), _num(e["end"])
            if e["symbol"] == it["symbol"] and same_tx and e["exon_number"] in wanted:
                if s is not None and t is not None:
                    out.append((s, t))
        return out

    def deletions_touched(self, chrom: str, start: int, end: int) -> list[tuple[int, str]]:
        """Intragenic-deletion items any of whose named exons the interval overlaps.

        Returns:
            ``(first overlapped base, SYMBOL(ex<range>))`` per item.
        """
        chrom = norm_chrom(chrom)
        out = []
        for it in self._deletions:
            if norm_chrom(it["chr"]) != chrom:
                continue
            hit = [s for s, t in self._named[it["item_id"]] if s <= end and t >= start]
            if hit:
                out.append((min(hit), f"{it['symbol']}(ex{it['event_exons']})"))
        return out

    def match(self, segments: Sequence[CnSegment]) -> list[CnMatch]:
        """All matches of ``segments``, without duplicates, in segment order."""
        out: list[CnMatch] = []
        for seg in segments:
            seen: set[tuple[str, str]] = set()
            for m in self._match_one(seg):
                if (m.matched_table, m.item_id) not in seen:
                    seen.add((m.matched_table, m.item_id))
                    out.append(m)
        return out

    def _match_one(self, seg: CnSegment) -> list[CnMatch]:
        chrom, a, z, event = norm_chrom(seg.chrom), seg.start, seg.end, seg.event
        hits = self._exons.overlapping(chrom, a, z)
        out: list[CnMatch] = []
        first: dict[str, int] = {}
        for h in hits:
            first[h.values["symbol"]] = min(first.get(h.values["symbol"], h.start), h.start)
        for symbol in dict.fromkeys(h.values["symbol"] for h in hits):
            for item_id in self._cnv.get((symbol, event), []):
                out.append(
                    CnMatch(
                        seg.obs_id,
                        "cnv",
                        item_id,
                        f"5 {event} over {symbol} coding exons",
                        f"{symbol} {event}",
                        symbol,
                        first[symbol],
                    )
                )
            term = _LOF_TERM.get(event)
            for lf in self._lof.get(symbol, []):
                if term is None or term not in lf["lof_consequences"].split(";"):
                    continue
                own = [
                    h
                    for h in hits
                    if h.values["symbol"] == symbol
                    and lf["transcript"]
                    in (h.values["transcript_id"], h.values["refseq_equivalent"])
                ]
                if own:
                    out.append(
                        CnMatch(
                            seg.obs_id,
                            "lof",
                            lf["item_id"],
                            f"6 {term} over coding exons of {lf['transcript']}",
                            f"{symbol} loss of function",
                            symbol,
                            first[symbol],
                        )
                    )
        if event in LOSS_EVENTS:
            out += self._deletions_of(seg, chrom, a, z, event)
        out += self._regions_of(seg, chrom, a, z, event)
        return out

    def _deletions_of(
        self, seg: CnSegment, chrom: str, a: int, z: int, event: str
    ) -> list[CnMatch]:
        out = []
        for it in self._deletions:
            es, ee = _num(it["event_start"]), _num(it["event_end"])
            if norm_chrom(it["chr"]) != chrom or es is None or ee is None:
                continue
            if not (a <= es and z >= ee):
                continue
            if not any(_num(x) is not None for x in it["event_exons"].split("-")):
                continue
            if any(s <= z and t >= a for s, t in self._neighbours[it["item_id"]]):
                continue
            out.append(
                CnMatch(
                    seg.obs_id,
                    "svs",
                    it["item_id"],
                    f"4 {event} covers {it['region']} of {it['refseq_equivalent']}",
                    f"{it['symbol']} {it['region']} deletion",
                    it["symbol"],
                    es,
                )
            )
        return out

    def _regions_of(self, seg: CnSegment, chrom: str, a: int, z: int, event: str) -> list[CnMatch]:
        out = []
        for r in self._regions:
            s, e = _num(r["start"]), _num(r["end"])
            if r["chr"] != chrom or s is None or e is None or s > z or e < a:
                continue
            if not (
                r["event"] == event
                or (event in ("loss", "homozygous_deletion") and r["event"] == "loss")
            ):
                continue
            out.append(
                CnMatch(
                    seg.obs_id,
                    "regions",
                    r["item_id"],
                    "5 region overlap",
                    _region_entry(r["name"], r["event"]),
                    r["name"],
                    s,
                )
            )
        return out

"""Match breakend pairs to the Dictionary's fusion, interval, window and loss-of-function items.

A port of the Dictionary client's structural-variant matching (client 0.9.1). Four rule
sets, applied to each observed breakend pair:

* Fusions: a junction between a driver gene and its partner, each breakend in an
  intron the item admits (a breakend inside exon E counts for intron E-1 or E),
  with the orientations joining the partner's 5' part to the driver's 3' part (or
  the mirror for a 5' driver), and the reading frame the item requires. Several
  partner genes at one breakend: the best passing one is kept.
* Structural-variant intervals: an intragenic deletion, duplication or inversion
  whose breakends lie in the item's breakend intervals, or a breakend in the item's
  introns with its named exons kept.
* Flank windows: a breakend in a gene's flank window and the other breakend at the
  item's partner locus, or anywhere outside the window; for a regulatory-region
  deletion, a deletion with a breakend in the window and no coding sequence in its span.
* Loss of function: a structural variant that changes a gene's coding sequence; a
  duplication only with both breakends in the gene, and an event inside one coding
  exon only when its length shifts the reading frame or is not known.

Nothing here applies a threshold.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import pandas as pd

from vcf2curator.dictionary.placement import (
    Build,
    Placement,
    PlacementTables,
    Placer,
    declared_exons,
    norm_chrom,
    place_on,
)
from vcf2curator.dictionary.release import Release

_SEGMENT_TYPES = frozenset(
    {"deletion", "duplication", "insertion", "ins", "del", "dup", "inversion", "inv"}
)
_INTERVAL_TYPE = {
    "intragenic_deletion": "deletion",
    "internal_tandem_duplication": "duplication",
    "partial_tandem_duplication": "duplication",
    "intragenic_inversion": "inversion",
}
_DELETION = frozenset({"deletion", "del"})
_DUPLICATION = frozenset({"duplication", "dup"})
_INVERSION = frozenset({"inversion", "inv"})
_ONE_ENDED = frozenset({"translocation", "tra", "bnd"})
_NO_FRAME_CONFLICT = ("in_frame", "not_required", "five_prime_untranslated")


@dataclass(frozen=True)
class SvObservation:
    """One observed breakend pair.

    Attributes:
        obs_id: Identifier of the observation.
        chr1: Contig of breakend 1.
        pos1: Position of breakend 1, or ``None``.
        chr2: Contig of breakend 2.
        pos2: Position of breakend 2, or ``None``.
        sv_type: ``deletion``, ``duplication``, ``inversion``, ``translocation`` or ``other``.
        junction_observed: Whether the pair is an observed junction (fusion rules apply).
        gene1: Gene named by the caller for breakend 1, used where no gene holds it.
        gene2: Gene named by the caller for breakend 2.
        orient1: ``+`` when the retained segment lies left of breakend 1, ``-`` right, or empty.
        orient2: The same for breakend 2.
        cipos1: Confidence interval offsets around breakend 1, or ``None``.
        cipos2: The same for breakend 2.
    """

    obs_id: str
    chr1: str
    pos1: int | None
    chr2: str
    pos2: int | None
    sv_type: str
    junction_observed: bool
    gene1: str = ""
    gene2: str = ""
    orient1: str = ""
    orient2: str = ""
    cipos1: tuple[int, int] | None = None
    cipos2: tuple[int, int] | None = None


@dataclass(frozen=True)
class SvMatch:
    """One Dictionary item an observation matched.

    Attributes:
        obs_id: The observation.
        matched_table: ``fusions``, ``svs`` or ``lof``.
        item_id: The item.
        symbol: The item's gene (the driver for a fusion).
        clause: The rule that matched.
        direction: ``ok``, ``unknown`` (fusions), else empty.
        frame: ``in_frame``, ``internal_start``, ``five_prime_untranslated`` (the gene
            without the translation start is joined before its own coding start, so no
            reading frame crosses the junction), ``unknown`` or ``not_required`` (fusions);
            ``ambiguous`` for an interval matched only by an imprecise breakend;
            ``frameshift`` or ``unknown`` for a loss of function inside one coding exon;
            else empty.
        partner_observed: The partner gene of a fusion, or the genes at the other breakend
            of a flank-window match.
        breakend_in_exon: ``driver``, ``partner`` or ``both`` for a fusion matched through
            a breakend inside an exon; else empty.
        driver_position: ``3prime`` or ``5prime`` for a fusion; else empty.
    """

    obs_id: str
    matched_table: str
    item_id: str
    symbol: str
    clause: str
    direction: str = ""
    frame: str = ""
    partner_observed: str = ""
    breakend_in_exon: str = ""
    driver_position: str = ""


@dataclass(frozen=True)
class _Site:
    """A gene at one breakend, as the fusion rules read it."""

    symbol: str
    kind: str
    number: str
    phase: str
    utr: str
    strand: str | None
    src: str
    order: int


def _records(table: pd.DataFrame) -> list[dict[str, str]]:
    return [{str(k): str(v) for k, v in r.items()} for r in table.to_dict("records")]


def _num(value: str) -> int | None:
    try:
        return int(value)
    except ValueError:
        return None


def intron_in_range(number: str, required: str) -> bool:
    """Whether intron ``number`` is in a range such as ``*``, ``1``, ``2-4`` or ``1|3-5``."""
    n = _num(number)
    if n is None:
        return False
    if required == "*":
        return True
    for part in required.split("|"):
        if "-" in part:
            lo, hi = (int(v) for v in part.split("-"))
            if lo <= n <= hi:
                return True
        elif _num(part) == n:
            return True
    return False


def _in_range(kind: str, number: str, required: str) -> bool:
    if kind == "int":
        return intron_in_range(number, required)
    n = _num(number)
    if kind == "ex" and n is not None:
        return intron_in_range(str(n - 1), required) or intron_in_range(number, required)
    return False


def _coding_segments(release: Release, build: Build) -> dict[str, list[tuple[str, int, int]]]:
    """Coding part of every exon of each gene's declared transcript, as (chromosome, lo, hi)."""
    rows = [
        r
        for r in _records(declared_exons(release, build))
        if r["coding"] != "no" and r["cds_start_pos"] != "" and r["cds_end_pos"] != ""
    ]
    total: dict[str, int] = {}
    for r in rows:
        total[r["symbol"]] = max(total.get(r["symbol"], 0), int(r["cds_end_pos"]))
    out: dict[str, list[tuple[str, int, int]]] = {}
    for r in rows:
        start, end = int(r["start"]), int(r["end"])
        c1, c2 = int(r["cds_start_pos"]), int(r["cds_end_pos"])
        length = c2 - c1 + 1
        first, last = c1 == 1, c2 == total[r["symbol"]]
        partial = r["coding"] == "partial" and first != last
        plus = r["strand"] == "+"
        lo, hi = start, end
        # A partly coding first exon keeps its 3' part, a partly coding last exon its 5' part.
        if partial and first:
            lo, hi = (end - length + 1, hi) if plus else (lo, start + length - 1)
        if partial and last:
            lo, hi = (lo, start + length - 1) if plus else (end - length + 1, hi)
        if lo <= hi:
            out.setdefault(r["symbol"], []).append((norm_chrom(r["chr"]), lo, hi))
    return out


class SvMatcher:
    """Matches observed breakend pairs on one build.

    Args:
        release: The Dictionary release.
        placer: The release's placement on the same build, with or without the partner
            gene tables; with them, the partner breakend of an any-partner fusion item
            that states driver introns may lie in a gene outside the release.
    """

    def __init__(self, release: Release, placer: Placer) -> None:
        self._placer = placer
        build = placer.build
        self._fusions = _records(release.table("fusions"))
        self._by_driver: dict[str, list[int]] = {}
        for fk, f in enumerate(self._fusions):
            self._by_driver.setdefault(f["driver_symbol"], []).append(fk)
        svs = release.table("structural_variants")
        self._sv_symbol = dict(zip(svs["item_id"], svs["symbol"], strict=True))
        self._sv_partner = dict(zip(svs["item_id"], svs["partner_locus"], strict=True))
        self._intervals: dict[str, list[dict[str, str]]] = {}
        for it in _records(release.table(f"sv_intervals_{build}")):
            self._intervals.setdefault(it["symbol"], []).append(it)
        self._windows = [
            w
            for w in _records(release.table(f"sv_windows_{build}"))
            if w["item_id"] in self._sv_symbol
            and _num(w["window_start"]) is not None
            and _num(w["window_end"]) is not None
        ]
        self.generic_windows = frozenset(
            w["item_id"] for w in self._windows if self._sv_partner[w["item_id"]] in ("*", "")
        )
        """Item ids of flank-window items whose partner is any locus."""
        self._lof: dict[str, list[dict[str, str]]] = {}
        for item in _records(release.table("lof_items")):
            self._lof.setdefault(item["symbol"], []).append(item)
        self._coding = _coding_segments(release, build)
        self._exons = _records(release.table(f"exons_{build}"))

    def match(self, observations: Sequence[SvObservation]) -> list[SvMatch]:
        """All matches of ``observations``, without duplicates."""
        seen: set[SvMatch] = set()
        out: list[SvMatch] = []
        for obs in observations:
            for m in self._match_one(obs):
                if m not in seen:
                    seen.add(m)
                    out.append(m)
        return out

    # -- one observation ---------------------------------------------------

    def _match_one(self, obs: SvObservation) -> list[SvMatch]:
        chroms = (norm_chrom(obs.chr1), norm_chrom(obs.chr2))
        positions = (obs.pos1, obs.pos2)
        release = self._placer.release_tables

        def place(j: int) -> list[Placement]:
            p = positions[j]
            return place_on(release, chroms[j], p, "release") if p is not None else []

        placed = (place(0), place(1))
        named = (obs.gene1, obs.gene2)

        # Genes at each breakend: release genes, else partner genes, else the one the caller names.
        def genes_at(j: int) -> list[str]:
            p = positions[j]
            found = placed[j] or (self._placer.place(chroms[j], p) if p is not None else [])
            if found:
                return [g.symbol for g in found]
            return [named[j]] if named[j] else []

        genes = (genes_at(0), genes_at(1))
        out: list[SvMatch] = []
        if obs.junction_observed:
            out += self._fusions_of(obs, chroms, positions, placed)
        out += self._intervals_of(obs, chroms, genes)
        out += self._windows_of(obs, chroms, positions, genes)
        out += self._lof_of(obs, chroms, positions, placed, genes)
        return out

    # -- fusions -------------------------------------------------------------

    def _sites(
        self, tables: PlacementTables, placements: list[Placement], pos: int, src: str, offset: int
    ) -> list[_Site]:
        sites = []
        for i, p in enumerate(placements, start=1):
            span = tables.genes.get(p.symbol)
            strand = span.strand if span is not None else None
            kind, number, phase = p.kind, p.number, p.phase
            # Intron 0: the stretch of the locus 5' of the transcript's first exon.
            if kind == "" and span is not None and span.first_exon is not None:
                e_s, e_e = span.first_exon
                if (strand == "+" and pos < e_s) or (strand == "-" and pos > e_e):
                    kind, number, phase = "int", "0", ""
            utr = ""
            if span is not None and span.coding is not None and strand:
                lo, hi = span.coding
                if (strand == "+" and pos < lo) or (strand == "-" and pos > hi):
                    utr = "5"
                elif (strand == "+" and pos > hi) or (strand == "-" and pos < lo):
                    utr = "3"
            sites.append(_Site(p.symbol, kind, number, phase, utr, strand, src, offset + i))
        return sites

    def _fusion_sites(
        self,
        obs: SvObservation,
        chroms: tuple[str, str],
        positions: tuple[int | None, int | None],
        placed: tuple[list[Placement], list[Placement]],
    ) -> tuple[dict[str, _Site], dict[str, _Site]]:
        named = (obs.gene1, obs.gene2)
        result: list[dict[str, _Site]] = []
        for j in (0, 1):
            pos = positions[j]
            sites: list[_Site] = []
            if pos is not None:
                sites += self._sites(self._placer.release_tables, placed[j], pos, "rel", 0)
                partners = self._placer.partner_tables
                if partners is not None:
                    found = place_on(partners, chroms[j], pos, "partner_model")
                    sites += self._sites(partners, found, pos, "pm", 100000)
            if not sites and named[j]:
                sites.append(_Site(named[j], "", "", "", "", None, "name", 200000))
            by_symbol: dict[str, _Site] = {}
            for s in sorted(sites, key=lambda s: s.order):
                by_symbol.setdefault(s.symbol, s)
            result.append(by_symbol)
        return result[0], result[1]

    def _fusions_of(
        self,
        obs: SvObservation,
        chroms: tuple[str, str],
        positions: tuple[int | None, int | None],
        placed: tuple[list[Placement], list[Placement]],
    ) -> list[SvMatch]:
        sites = self._fusion_sites(obs, chroms, positions, placed)
        orients = (obs.orient1, obs.orient2)
        # Per fusion item, the driver at breakend 1 is tried before breakend 2.
        chosen: dict[int, SvMatch] = {}
        for d in (0, 1):
            o = 1 - d
            for driver in sites[d].values():
                if driver.src == "pm":
                    continue
                for fk in self._by_driver.get(driver.symbol, []):
                    if fk in chosen:
                        continue
                    m = self._best_partner(
                        obs.obs_id, self._fusions[fk], driver, sites[o], orients[d], orients[o]
                    )
                    if m is not None:
                        chosen[fk] = m
        return [chosen[fk] for fk in sorted(chosen)]

    def _best_partner(
        self,
        obs_id: str,
        f: dict[str, str],
        driver: _Site,
        partner_sites: dict[str, _Site],
        o_driver: str,
        o_partner: str,
    ) -> SvMatch | None:
        """The best partner gene for one item and driver: direction known, then frame known."""
        any_partner = f["partner_symbol"] == "*"
        d_star = f["driver_introns"] == "*"
        if d_star:
            driver_ok = driver.src == "rel"
        else:
            driver_ok = _in_range(driver.kind, driver.number, f["driver_introns"])
        if not driver_ok:
            return None
        p_req = f["partner_introns"]
        need_p = not any_partner and p_req not in ("", "*")
        best: tuple[int, int, SvMatch] | None = None
        for partner in partner_sites.values():
            if any_partner:
                if partner.symbol == f["driver_symbol"] or (d_star and partner.src == "pm"):
                    continue
            elif partner.symbol != f["partner_symbol"]:
                continue
            if need_p and not _in_range(partner.kind, partner.number, p_req):
                continue
            direction = self._direction(f, driver, partner, o_driver, o_partner)
            frame = self._frame(f, driver, partner)
            if direction == "wrong" or frame == "out_of_frame":
                continue
            frame_rank = 0 if frame in _NO_FRAME_CONFLICT else 1 if frame == "internal_start" else 2
            rank = (direction != "ok") * 4 + frame_rank
            if best is not None and (rank, partner.order) >= best[:2]:
                continue
            d_ex, p_ex = driver.kind == "ex", partner.kind == "ex"
            in_exon = "both" if d_ex and p_ex else "driver" if d_ex else "partner" if p_ex else ""
            clause = (
                f"3 junction with driver intron in {f['driver_introns']} "
                f"and partner intron in {p_req or '*'}"
            )
            m = SvMatch(
                obs_id,
                "fusions",
                f["item_id"],
                f["driver_symbol"],
                clause,
                direction=direction,
                frame=frame,
                partner_observed=partner.symbol,
                breakend_in_exon=in_exon,
                driver_position=f["driver_position"],
            )
            best = (rank, partner.order, m)
        return best[2] if best is not None else None

    @staticmethod
    def _direction(
        f: dict[str, str], driver: _Site, partner: _Site, o_driver: str, o_partner: str
    ) -> str:
        if driver.strand is None or partner.strand is None or not o_driver or not o_partner:
            return "unknown"
        # The partner keeps its 5' part and a 3' driver its 3' part; the mirror for a 5' driver.
        if f["driver_position"] == "3prime":
            good = driver.strand != o_driver and partner.strand == o_partner
        else:
            good = driver.strand == o_driver and partner.strand != o_partner
        return "ok" if good else "wrong"

    @staticmethod
    def _frame(f: dict[str, str], driver: _Site, partner: _Site) -> str:
        requirement = f["frame_requirement"]
        if requirement == "any":
            return "not_required"
        if driver.kind == "ex" or partner.kind == "ex":
            return "unknown"
        d_int, p_int = driver.kind == "int", partner.kind == "int"
        dph = driver.phase if d_int else ""
        pph = partner.phase if p_int else ""
        dutr = driver.utr if d_int and not dph else ""
        putr = partner.utr if p_int and not pph else ""
        if requirement == "in_frame":
            three_is_driver = f["driver_position"] == "3prime"
            ph5, ph3 = (pph, dph) if three_is_driver else (dph, pph)
            in5, in3 = (p_int, d_int) if three_is_driver else (d_int, p_int)
            utr3 = dutr if three_is_driver else putr
            if not in5 or not in3:
                return "unknown"
            if not ph5:
                return "out_of_frame"
            if not ph3:
                return "unknown" if utr3 == "5" else "out_of_frame"
            return "in_frame" if ph5 == ph3 else "out_of_frame"
        if requirement == "coding_start_in_driver":
            # The driver carries the translation start; the partner's phase never rejects.
            if not p_int:
                return "unknown"
            if d_int and not dph and dutr == "3":
                return "out_of_frame"
            if not pph:
                return "in_frame" if putr == "3" else "five_prime_untranslated"
            if not d_int:
                return "unknown"
            if not dph:
                return "unknown" if dutr == "5" else "out_of_frame"
            return "in_frame" if dph == pph else "internal_start"
        if requirement == "coding_start_in_partner":
            if p_int and not pph and putr == "3":
                return "out_of_frame"
            if d_int and not dph:
                return "in_frame" if dutr == "3" else "five_prime_untranslated"
            if not p_int:
                return "unknown"
            if not pph:
                return "in_frame"
            if not d_int:
                return "unknown"
            return "in_frame" if dph == pph else "internal_start"
        return "unknown"

    # -- structural-variant intervals ----------------------------------------

    def _intervals_of(
        self, obs: SvObservation, chroms: tuple[str, str], genes: tuple[list[str], list[str]]
    ) -> list[SvMatch]:
        cis = (_ci(obs.pos1, obs.cipos1), _ci(obs.pos2, obs.cipos2))
        out = []
        for symbol in dict.fromkeys(genes[0] + genes[1]):
            for it in self._intervals.get(symbol, []):
                want = _INTERVAL_TYPE.get(it["sv_class"], "any")
                if want != "any" and obs.sv_type.lower() != want:
                    continue
                a = (_num(it["breakend_a_start"]), _num(it["breakend_a_end"]))
                b = (_num(it["breakend_b_start"]), _num(it["breakend_b_end"]))
                chrom = norm_chrom(it["chr"])

                def inside(j: int, bounds: tuple[int | None, int | None], c: str = chrom) -> str:
                    lo_b, hi_b = bounds
                    if lo_b is None or hi_b is None:
                        return "unbounded"
                    ci = cis[j]
                    if c != chroms[j] or ci is None:
                        return "no"
                    if ci[0] >= lo_b and ci[1] <= hi_b:
                        return "yes"
                    if ci[1] >= lo_b and ci[0] <= hi_b:
                        return "ambiguous"
                    return "no"

                if it["breakend_rule"] == "one_breakend_in_interval":
                    result = _either(inside(0, a), inside(1, a))
                elif it["breakend_rule"] == "breakend_in_introns_exons_retained":
                    if (
                        obs.pos1 is not None
                        and obs.pos2 is not None
                        and chroms == (chrom, chrom)
                        and obs.sv_type.lower() not in _ONE_ENDED
                    ):
                        result = _both(
                            _either(inside(0, a), inside(1, a)), self._exons_kept(obs, it, cis)
                        )
                    else:
                        # Only the junction is seen: it counts in the 3'-most intron.
                        result = _either(inside(0, b), inside(1, b))
                else:
                    result = _either(
                        _both(inside(0, a), inside(1, b)), _both(inside(0, b), inside(1, a))
                    )
                if result == "no":
                    continue
                out.append(
                    SvMatch(
                        obs.obs_id,
                        "svs",
                        it["item_id"],
                        self._sv_symbol.get(it["item_id"], ""),
                        f"4 {it['sv_class']} {it['region']} of {it['refseq_equivalent']} "
                        f"({it['breakend_rule']})",
                        frame="ambiguous" if result == "ambiguous" else "",
                    )
                )
        return out

    def _exons_kept(
        self,
        obs: SvObservation,
        it: dict[str, str],
        cis: tuple[tuple[int, int] | None, tuple[int, int] | None],
    ) -> str:
        """Whether an event with both ends on the chromosome keeps the item's named exons."""
        if obs.sv_type.lower() in _DUPLICATION:
            return "yes"
        if obs.pos1 is None or obs.pos2 is None or cis[0] is None or cis[1] is None:
            return "yes"
        low, high = (cis[0], cis[1]) if obs.pos1 <= obs.pos2 else (cis[1], cis[0])
        numbers = [n for v in it["event_exons"].split("-") if (n := _num(v)) is not None]
        if not numbers:
            return "yes"
        kept = [
            (s, t)
            for e in self._exons
            if (
                e["transcript_id"] == it["transcript_id"]
                or e["refseq_equivalent"] == it["refseq_equivalent"]
            )
            and (n := _num(e["exon_number"])) is not None
            and min(numbers) <= n <= max(numbers)
            and (s := _num(e["start"])) is not None
            and (t := _num(e["end"])) is not None
        ]

        def holds(a: int, z: int) -> bool:
            return a <= z and any(s <= z and t >= a for s, t in kept)

        if not holds(low[0], high[1]):
            return "yes"
        return "no" if holds(low[1], high[0]) else "ambiguous"

    # -- flank windows -------------------------------------------------------

    def _windows_of(
        self,
        obs: SvObservation,
        chroms: tuple[str, str],
        positions: tuple[int | None, int | None],
        genes: tuple[list[str], list[str]],
    ) -> list[SvMatch]:
        out = []
        for w in self._windows:
            ws, we = int(w["window_start"]), int(w["window_end"])
            wc = norm_chrom(w["chr"])

            def in_window(j: int, c: str = wc, lo: int = ws, hi: int = we) -> bool:
                p = positions[j]
                return chroms[j] == c and p is not None and lo <= p <= hi

            locus = self._sv_partner.get(w["item_id"], "")
            generic = locus in ("*", "")
            deletion = w["sv_class"] == "regulatory_region_deletion"
            for d in (0, 1):
                o = 1 - d
                if not in_window(d):
                    continue
                if deletion:
                    ok = self._spares_coding(obs, w["symbol"], chroms, positions)
                elif generic:
                    ok = not in_window(o)
                else:
                    ok = any(g.startswith(locus) for g in genes[o])
                if not ok:
                    continue
                other = "another locus" if generic else locus
                clause = (
                    f"4 regulatory_region_deletion: deletion with a breakend in the flank window "
                    f"of {w['symbol']}, no coding sequence in its span"
                    if deletion
                    else f"4 {w['sv_class']}: breakend in the flank window of {w['symbol']}, "
                    f"other breakend in {other}"
                )
                out.append(
                    SvMatch(
                        obs.obs_id,
                        "svs",
                        w["item_id"],
                        self._sv_symbol.get(w["item_id"], ""),
                        clause,
                        partner_observed="/".join(genes[o]),
                    )
                )
                break
        return out

    def _spares_coding(
        self,
        obs: SvObservation,
        symbol: str,
        chroms: tuple[str, str],
        positions: tuple[int | None, int | None],
    ) -> bool:
        """Whether the event is a deletion whose span holds no coding sequence of the gene."""
        p1, p2 = positions
        if obs.sv_type.lower() not in _DELETION or p1 is None or p2 is None:
            return False
        if chroms[0] != chroms[1]:
            return False
        lo, hi = min(p1, p2), max(p1, p2)
        return not any(s <= hi and t >= lo for _, s, t in self._coding.get(symbol, []))

    # -- loss of function ----------------------------------------------------

    def _lof_of(
        self,
        obs: SvObservation,
        chroms: tuple[str, str],
        positions: tuple[int | None, int | None],
        placed: tuple[list[Placement], list[Placement]],
        genes: tuple[list[str], list[str]],
    ) -> list[SvMatch]:
        sv_type = obs.sv_type.lower()
        segment = sv_type in _SEGMENT_TYPES
        term = (
            "intragenic_inversion" if sv_type in ("inversion", "inv") else "intragenic_breakpoint"
        )
        introns = (
            self._intron_numbers(placed[0], positions[0]),
            self._intron_numbers(placed[1], positions[1]),
        )
        out = []
        for symbol in dict.fromkeys(genes[0] + genes[1]):
            segments = self._coding.get(symbol)
            items = self._lof.get(symbol)
            if not segments or not items:
                continue
            gchr = segments[0][0]
            lo = min(s[1] for s in segments)
            hi = max(s[2] for s in segments)
            p1 = positions[0] if positions[0] is not None and chroms[0] == gchr else None
            p2 = positions[1] if positions[1] is not None and chroms[1] == gchr else None

            def coding_overlap(a: int, b: int, segs: list[tuple[str, int, int]] = segments) -> bool:
                return any(s[1] <= b and s[2] >= a for s in segs)

            n1, n2 = introns[0].get(symbol), introns[1].get(symbol)
            same_intron = n1 is not None and n2 is not None and n1 == n2
            if segment and p1 is not None and p2 is not None:
                changes = (
                    coding_overlap(min(p1, p2), max(p1, p2))
                    or coding_overlap(p1, p1)
                    or coding_overlap(p2, p2)
                )
            else:
                changes = any(p is not None and lo <= p <= hi for p in (p1, p2))
            if same_intron or not changes:
                continue
            # With one end outside the gene, a duplication leaves a complete copy.
            if sv_type in _DUPLICATION and not (symbol in genes[0] and symbol in genes[1]):
                continue
            frame = ""
            if segment and p1 is not None and p2 is not None:
                exon1, exon2 = _segment_of(segments, p1), _segment_of(segments, p2)
                if exon1 is not None and exon1 == exon2:
                    frame = _exon_frame(obs, sv_type, p1, p2)
            if frame == "in_frame":
                continue
            for item in items:
                if term in item["lof_consequences"].split(";"):
                    out.append(
                        SvMatch(
                            obs.obs_id,
                            "lof",
                            item["item_id"],
                            item["symbol"],
                            f"6 {term} inside {symbol}",
                            frame=frame,
                        )
                    )
        return out

    def _intron_numbers(self, placements: list[Placement], pos: int | None) -> dict[str, str]:
        """Intron number per release gene at a breakend; intron 0 5' of the first exon."""
        out: dict[str, str] = {}
        if pos is None:
            return out
        genes = self._placer.release_tables.genes
        for p in placements:
            if p.symbol in out:
                continue
            if p.kind == "int":
                out[p.symbol] = p.number
            elif p.kind == "":
                span = genes.get(p.symbol)
                if span is None or span.first_exon is None:
                    continue
                e_s, e_e = span.first_exon
                if (span.strand == "+" and pos < e_s) or (span.strand == "-" and pos > e_e):
                    out[p.symbol] = "0"
        return out


def _ci(pos: int | None, cipos: tuple[int, int] | None) -> tuple[int, int] | None:
    if pos is None:
        return None
    if cipos is None:
        return (pos, pos)
    return (pos + min(cipos), pos + max(cipos))


def _segment_of(segments: list[tuple[str, int, int]], pos: int) -> int | None:
    """Index of the coding segment holding ``pos``."""
    return next((i for i, (_, lo, hi) in enumerate(segments) if lo <= pos <= hi), None)


def _exon_frame(obs: SvObservation, sv_type: str, p1: int, p2: int) -> str:
    """Frame of an event with both ends in one coding exon, from its length.

    ``in_frame`` for an inversion or a length that is a multiple of three, ``frameshift``
    for another length, ``unknown`` when the length cannot be computed (no orientation, an
    imprecise breakend, another event type).
    """
    if sv_type in _INVERSION:
        return "in_frame"
    if any(ci is not None and ci[0] != ci[1] for ci in (obs.cipos1, obs.cipos2)):
        return "unknown"
    lo, hi = min(p1, p2), max(p1, p2)
    sides = (obs.orient1, obs.orient2) if p1 <= p2 else (obs.orient2, obs.orient1)
    if sv_type in _DELETION and sides == ("+", "-"):
        length = hi - lo - 1
    elif sv_type in _DUPLICATION and sides == ("-", "+"):
        length = hi - lo + 1
    else:
        return "unknown"
    return "in_frame" if length % 3 == 0 else "frameshift"


def _either(u: str, v: str) -> str:
    if "yes" in (u, v):
        return "yes"
    if "ambiguous" in (u, v):
        return "ambiguous"
    return "no"


def _both(u: str, v: str) -> str:
    if "no" in (u, v):
        return "no"
    if "ambiguous" in (u, v):
        return "ambiguous"
    return "yes"

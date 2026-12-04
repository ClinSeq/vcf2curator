"""Summarise a breakend pair's Dictionary matches for the Curator table."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from vcf2curator.dictionary.sv_match import SvMatch

FUSION = "FUSION"
ACTIVATION = "ACTIVATION"
INACTIVATION = "INACTIVATION"


@dataclass(frozen=True)
class SvReading:
    """The Dictionary's reading of one breakend pair.

    Attributes:
        assessment: ``FUSION`` when a fusion item matched, else ``ACTIVATION`` when an
            interval or flank-window item matched with both breakends placed, else
            ``INACTIVATION`` when a loss-of-function item matched, else empty.
        entries: One entry per reading, e.g. ``GENEC::GENEA fusion [in_frame; verified]``,
            ``GENEB activation``, ``GENEA inactivation``.
    """

    assessment: str
    entries: tuple[str, ...]


def _fusion_entry(m: SvMatch) -> str:
    five, three = (
        (m.partner_observed, m.symbol)
        if m.driver_position == "3prime"
        else (m.symbol, m.partner_observed)
    )
    geometry = "verified" if m.direction == "ok" else "assumed"
    return f"{five}::{three} fusion [{m.frame}; {geometry}]"


def sv_reading(matches: Sequence[SvMatch]) -> SvReading:
    """The reading of one breakend pair from its matches."""
    fusions = [m for m in matches if m.matched_table == "fusions"]
    activations = [m for m in matches if m.matched_table == "svs" and m.frame != "ambiguous"]
    losses = [m for m in matches if m.matched_table == "lof"]
    if fusions:
        assessment = FUSION
    elif activations:
        assessment = ACTIVATION
    elif losses:
        assessment = INACTIVATION
    else:
        assessment = ""
    entries = (
        [_fusion_entry(m) for m in fusions]
        + [f"{m.symbol} activation" for m in activations]
        + [f"{m.symbol} inactivation" for m in losses]
    )
    return SvReading(assessment, tuple(dict.fromkeys(entries)))

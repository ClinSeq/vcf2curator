"""Tests for the reading of a breakend pair's matches."""

from __future__ import annotations

from vcf2curator.dictionary import SvMatch, sv_reading


def _m(table: str, symbol: str, **kw: str) -> SvMatch:
    return SvMatch("o", table, f"{symbol}.x", symbol, "clause", **kw)


def test_fusion_named_five_prime_first() -> None:
    three = _m(
        "fusions",
        "GENEA",
        partner_observed="GENEC",
        direction="ok",
        frame="in_frame",
        driver_position="3prime",
    )
    five = _m(
        "fusions",
        "GENEB",
        partner_observed="GENEC",
        direction="unknown",
        frame="unknown",
        driver_position="5prime",
    )
    reading = sv_reading([three, five])
    assert reading.assessment == "FUSION"
    assert reading.entries == (
        "GENEC::GENEA fusion [in_frame; verified]",
        "GENEB::GENEC fusion [unknown; assumed]",
    )


def test_activation_before_inactivation_and_ambiguous_intervals_left_out() -> None:
    reading = sv_reading(
        [_m("lof", "GENEA"), _m("svs", "GENEB"), _m("svs", "GENEC", frame="ambiguous")]
    )
    assert reading.assessment == "ACTIVATION"
    assert reading.entries == ("GENEB activation", "GENEA inactivation")


def test_no_match_no_reading() -> None:
    assert sv_reading([]) == sv_reading([_m("svs", "GENEC", frame="ambiguous")])
    assert sv_reading([]).assessment == ""

"""Tests for structural-variant matching against a made-up release."""

from __future__ import annotations

from pathlib import Path

import pytest

from vcf2curator.dictionary import (
    Build,
    Placer,
    SvMatch,
    SvMatcher,
    SvObservation,
    read_partner_models,
    read_release,
)
from vcf2curator.dictionary.sv_match import intron_in_range


@pytest.fixture
def matcher(made_up_release: Path, made_up_partners: Path) -> SvMatcher:
    release = read_release(made_up_release)
    return SvMatcher(release, Placer(release, Build.HG19, read_partner_models(made_up_partners)))


@pytest.fixture
def release_only(made_up_release: Path) -> SvMatcher:
    release = read_release(made_up_release)
    return SvMatcher(release, Placer(release, Build.HG19))


def _obs(
    p1: tuple[str, int],
    p2: tuple[str, int],
    sv_type: str,
    *,
    junction: bool = True,
    gene1: str = "",
    orient1: str = "",
    orient2: str = "",
    cipos1: tuple[int, int] | None = None,
) -> SvObservation:
    return SvObservation(
        "o",
        p1[0],
        p1[1],
        p2[0],
        p2[1],
        sv_type,
        junction,
        gene1=gene1,
        orient1=orient1,
        orient2=orient2,
        cipos1=cipos1,
    )


def _of(matches: list[SvMatch], table: str) -> list[SvMatch]:
    return [m for m in matches if m.matched_table == table]


def test_intron_ranges() -> None:
    assert intron_in_range("3", "*")
    assert intron_in_range("3", "1|3-5")
    assert not intron_in_range("2", "1|3-5")
    assert not intron_in_range("m3", "*")


def test_fusion_to_a_partner_gene_in_frame(matcher: SvMatcher) -> None:
    # GENEC intron 1 (phase 2) joined to GENEA intron 2 (phase 2), GENEA the 3' driver.
    obs = _obs(("2", 11000), ("1", 3050), "translocation", orient1="+", orient2="-")
    (fusion,) = _of(matcher.match([obs]), "fusions")
    assert (fusion.item_id, fusion.direction, fusion.frame) == ("GENEA-ANY.001", "ok", "in_frame")
    assert fusion.partner_observed == "GENEC"
    assert fusion.breakend_in_exon == ""


def test_fusion_out_of_frame_or_wrong_direction_does_not_match(matcher: SvMatcher) -> None:
    # Intron 1 of GENEA has phase 1: out of frame with GENEC intron 1.
    out_of_frame = _obs(("2", 11000), ("1", 1500), "translocation", orient1="+", orient2="-")
    wrong = _obs(("2", 11000), ("1", 3050), "translocation", orient1="-", orient2="-")
    assert _of(matcher.match([out_of_frame, wrong]), "fusions") == []


def test_fusion_needs_an_observed_junction(matcher: SvMatcher) -> None:
    obs = _obs(("2", 11000), ("1", 3050), "translocation", orient1="+", orient2="-", junction=False)
    assert _of(matcher.match([obs]), "fusions") == []


def test_fusion_to_a_named_partner_without_partner_tables(release_only: SvMatcher) -> None:
    obs = _obs(("2", 11000), ("1", 3050), "translocation", gene1="GENEC")
    (fusion,) = _of(release_only.match([obs]), "fusions")
    assert (fusion.direction, fusion.frame, fusion.partner_observed) == (
        "unknown",
        "unknown",
        "GENEC",
    )


def test_breakend_inside_an_exon_counts_for_the_adjacent_introns(matcher: SvMatcher) -> None:
    obs = _obs(("2", 11000), ("1", 2050), "translocation", orient1="+", orient2="-")
    (fusion,) = _of(matcher.match([obs]), "fusions")
    assert (fusion.frame, fusion.breakend_in_exon) == ("unknown", "driver")


def test_interval_item_by_both_breakends(matcher: SvMatcher) -> None:
    exact = _obs(("1", 5000), ("1", 5800), "deletion", junction=False)
    (m,) = _of(matcher.match([exact]), "svs")
    assert (m.item_id, m.frame) == ("GENEB.del.001", "")
    imprecise = _obs(("1", 5000), ("1", 5800), "deletion", junction=False, cipos1=(-700, 700))
    assert [m.frame for m in _of(matcher.match([imprecise]), "svs")] == ["ambiguous"]
    wrong_type = _obs(("1", 5000), ("1", 5800), "duplication", junction=False)
    assert _of(matcher.match([wrong_type]), "svs") == []


def test_flank_window_with_the_other_breakend_elsewhere(matcher: SvMatcher) -> None:
    away = _obs(("1", 6500), ("2", 11000), "translocation", junction=False)
    (m,) = _of(matcher.match([away]), "svs")
    assert m.item_id == "GENEB.flank.001"
    inside = _obs(("1", 6500), ("1", 6600), "deletion", junction=False)
    assert _of(matcher.match([inside]), "svs") == []


def test_loss_of_function_when_the_coding_sequence_changes(matcher: SvMatcher) -> None:
    deletion = _obs(("1", 1050), ("1", 2050), "deletion", junction=False)
    assert [m.clause for m in _of(matcher.match([deletion]), "lof")] == [
        "6 intragenic_breakpoint inside GENEA"
    ]
    inversion = _obs(("1", 1050), ("1", 2050), "inversion", junction=False)
    assert [m.clause for m in _of(matcher.match([inversion]), "lof")] == [
        "6 intragenic_inversion inside GENEA"
    ]
    same_intron = _obs(("1", 1200), ("1", 1800), "deletion", junction=False)
    assert _of(matcher.match([same_intron]), "lof") == []
    translocation = _obs(("1", 1500), ("2", 11000), "translocation", junction=False)
    assert len(_of(matcher.match([translocation]), "lof")) == 1

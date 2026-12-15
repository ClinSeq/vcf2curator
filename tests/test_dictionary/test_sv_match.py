"""Tests for structural-variant matching against a made-up release."""

from __future__ import annotations

from pathlib import Path

import pytest

from conftest import MADE_UP_RELEASE, write_release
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


@pytest.mark.parametrize(
    ("sv_type", "end", "sides", "cipos", "frame"),
    [
        ("deletion", 1053, ("+", "-"), None, "frameshift"),  # two bases
        ("deletion", 1054, ("+", "-"), None, None),  # three bases
        ("duplication", 1051, ("-", "+"), None, "frameshift"),  # two bases
        ("duplication", 1052, ("-", "+"), None, None),  # three bases
        ("deletion", 1054, ("", ""), None, "unknown"),
        ("deletion", 1054, ("+", "-"), (-2, 2), "unknown"),
        ("insertion", 1054, ("+", "-"), None, "unknown"),
        ("inversion", 1053, ("+", "+"), None, None),
    ],
)
def test_event_inside_one_coding_exon_counts_when_the_frame_shifts(
    matcher: SvMatcher,
    sv_type: str,
    end: int,
    sides: tuple[str, str],
    cipos: tuple[int, int] | None,
    frame: str | None,
) -> None:
    event = _obs(("1", 1050), ("1", end), sv_type, orient1=sides[0], orient2=sides[1], cipos1=cipos)
    found = [m.frame for m in _of(matcher.match([event]), "lof")]
    assert found == ([] if frame is None else [frame])


def test_duplication_is_a_loss_of_function_only_inside_the_gene(matcher: SvMatcher) -> None:
    outside = _obs(("1", 100), ("1", 3050), "duplication", junction=False)
    assert _of(matcher.match([outside]), "lof") == []
    inside = _obs(("1", 1500), ("1", 3050), "duplication", junction=False)
    assert len(_of(matcher.match([inside]), "lof")) == 1
    deletion = _obs(("1", 100), ("1", 3050), "deletion", junction=False)
    assert len(_of(matcher.match([deletion]), "lof")) == 1


def _matcher_with(tmp_path: Path, tables: dict[str, str]) -> SvMatcher:
    release = read_release(write_release(tmp_path / "r", {**MADE_UP_RELEASE, **tables}))
    return SvMatcher(release, Placer(release, Build.HG19))


def test_start_carrying_fusion_joined_before_the_other_coding_start(tmp_path: Path) -> None:
    # GENEA's first exon is untranslated, so its intron 1 lies before its coding start.
    exons = MADE_UP_RELEASE["dictionary_exons_hg19.tsv"].replace(
        "1000\t1100\t1\t1\t1\t101\tyes", "1000\t1100\t1\t1\t\t\tno"
    )
    introns = MADE_UP_RELEASE["dictionary_introns_hg19.tsv"].replace(
        "1101\t1999\t1\t1\t1", "1101\t1999\t1\t1\t"
    )
    fusions = (
        "item_id\tdriver_symbol\tdriver_position\tpartner_symbol\tdriver_introns"
        "\tpartner_introns\tframe_requirement\n"
        "GENEA-GENEB.001\tGENEA\t3prime\tGENEB\t1-2\t*\tcoding_start_in_partner\n"
        "GENEB-GENEA.001\tGENEB\t3prime\tGENEA\t*\t*\tcoding_start_in_driver\n"
    )
    matcher = _matcher_with(
        tmp_path,
        {
            "dictionary_exons_hg19.tsv": exons,
            "dictionary_introns_hg19.tsv": introns,
            "dictionary_fusions.tsv": fusions,
        },
    )
    event = _obs(("1", 1500), ("1", 5800), "inversion")
    frames = {m.item_id: m.frame for m in _of(matcher.match([event]), "fusions")}
    assert frames == {
        "GENEA-GENEB.001": "five_prime_untranslated",
        "GENEB-GENEA.001": "five_prime_untranslated",
    }


def test_breakend_in_named_introns_with_named_exons_kept(tmp_path: Path) -> None:
    exons = MADE_UP_RELEASE["dictionary_exons_hg19.tsv"].splitlines()
    rows = [exons[0] + "\ttranscript_id\trefseq_equivalent"]
    rows += [line + ("\tTXA\tNM_A" if "GENEA" in line else "\tTXB\tNM_B") for line in exons[1:]]
    intervals = (
        "item_id\tsymbol\tsv_class\tregion\ttranscript_id\trefseq_equivalent\tchr\tevent_exons"
        "\tbreakend_a_start\tbreakend_a_end\tbreakend_b_start\tbreakend_b_end\tbreakend_rule\n"
        "GENEA.sv.001\tGENEA\tintragenic_breakpoint\tintrons 1-2\tTXA\tNM_A\t1\t1-2"
        "\t1101\t3999\t2101\t3999\tbreakend_in_introns_exons_retained\n"
    )
    svs = "item_id\tsymbol\tsv_class\tregion\tpartner_locus\nGENEA.sv.001\tGENEA\tx\t\t\n"
    matcher = _matcher_with(
        tmp_path,
        {
            "dictionary_exons_hg19.tsv": "\n".join(rows) + "\n",
            "dictionary_structural_variants.tsv": svs,
            "dictionary_sv_intervals_hg19.tsv": intervals,
        },
    )

    def frames(end: tuple[str, int], start: int, sv_type: str, **kw: tuple[int, int]) -> list[str]:
        event = _obs(("1", start), end, sv_type, junction=False, **kw)
        return [m.frame for m in _of(matcher.match([event]), "svs")]

    assert frames(("1", 4500), 3000, "deletion") == [""]  # exons 1-2 lie outside the event
    assert frames(("1", 3000), 1500, "deletion") == []  # removes exon 2
    assert frames(("1", 3000), 1500, "duplication") == [""]
    assert frames(("1", 4500), 2200, "deletion", cipos1=(-300, 300)) == ["ambiguous"]
    assert frames(("2", 11000), 3000, "translocation") == [""]
    assert frames(("2", 11000), 1500, "translocation") == []  # not the 3'-most intron


def test_regulatory_region_deletion_spares_the_coding_sequence(tmp_path: Path) -> None:
    window = MADE_UP_RELEASE["dictionary_sv_windows_hg19.tsv"].replace(
        "enhancer_hijack", "regulatory_region_deletion"
    )
    matcher = _matcher_with(tmp_path, {"dictionary_sv_windows_hg19.tsv": window})

    def hit(end: tuple[str, int], sv_type: str) -> bool:
        event = _obs(("1", 6500), end, sv_type, junction=False)
        return bool(_of(matcher.match([event]), "svs"))

    assert hit(("1", 9000), "deletion")
    assert not hit(("1", 5000), "deletion")  # its span holds GENEB exon 1
    assert not hit(("1", 9000), "duplication")
    assert not hit(("2", 11000), "translocation")


def test_window_names_a_partner_gene_at_the_other_breakend(matcher: SvMatcher) -> None:
    away = _obs(("1", 6500), ("2", 11000), "translocation", junction=False)
    (m,) = _of(matcher.match([away]), "svs")
    assert m.partner_observed == "GENEC"

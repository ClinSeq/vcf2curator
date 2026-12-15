"""Tests for small-variant matching against a made-up release."""

from __future__ import annotations

from pathlib import Path

import pytest

from conftest import write_release
from small_release import MADE_UP_SMALL_RELEASE
from vcf2curator.dictionary import Build, Release, read_release
from vcf2curator.dictionary.small_match import (
    SmallObservation,
    SmallVariantMatcher,
    SymbolNormaliser,
    codon_range_clause,
    hgvsp_short,
    indel_change,
    strip_version,
    vep_consequence,
)
from vcf2curator.dictionary.small_readings import SmallReader


def obs(
    pos: int = 1050,
    ref: str = "C",
    alt: str = "T",
    hgvs_p: str = "",
    consequence: str = "missense",
    transcript: str = "TXA.1",
    pathogenic: bool = False,
    chrom: str = "1",
    symbol: str = "GENEA",
    obs_id: str = "o1",
) -> SmallObservation:
    return SmallObservation(
        obs_id, chrom, pos, ref, alt, symbol, transcript, hgvs_p, consequence, pathogenic
    )


@pytest.fixture
def matcher(made_up_small_release: Path) -> SmallVariantMatcher:
    return SmallVariantMatcher(read_release(made_up_small_release), Build.HG19)


@pytest.fixture
def reader(made_up_small_release: Path) -> SmallReader:
    return SmallReader(read_release(made_up_small_release))


def items(matcher: SmallVariantMatcher, *calls: SmallObservation) -> set[tuple[str, str]]:
    return {(m.item_id, m.clause) for m in matcher.match(calls)}


def test_protein_change_on_an_equivalent_transcript(matcher: SmallVariantMatcher) -> None:
    (m,) = matcher.match([obs(hgvs_p="V600E")])
    assert (m.item_id, m.transcript_status) == ("GENEA.001", "equivalent")
    assert m.clause == "2a protein change on the declared transcript"


def test_differing_transcript_matches_only_when_relaxed(
    made_up_small_release: Path,
) -> None:
    release = read_release(made_up_small_release)
    call = obs(hgvs_p="V600E", transcript="ENSTX.1")
    (m,) = SmallVariantMatcher(release, Build.HG19).match([call])
    assert m.clause.endswith("(transcript differs)")
    assert SmallVariantMatcher(release, Build.HG19, relaxed=False).match([call]) == []
    assert (
        SmallVariantMatcher(release, Build.HG19).match([obs(hgvs_p="V600E", transcript="")]) == []
    )


@pytest.mark.parametrize(("hgvs_p", "hit"), [("G12D", True), ("G12A", False), ("G12X", False)])
def test_residue_rule_needs_an_allowed_alternate(
    matcher: SmallVariantMatcher, hgvs_p: str, hit: bool
) -> None:
    assert (("GENEA.002", "2b residue rule") in items(matcher, obs(hgvs_p=hgvs_p))) is hit


@pytest.mark.parametrize(
    ("hgvs_p", "hit"),
    [("E102_A105del", True), ("E102del", True), ("E99_A105del", False), ("E102fs", False)],
)
def test_codon_range_takes_in_frame_indels_inside_it(
    matcher: SmallVariantMatcher, hgvs_p: str, hit: bool
) -> None:
    got = items(matcher, obs(hgvs_p=hgvs_p, consequence="inframe_indel"))
    assert (("GENEA.003", "2c in-frame indel inside codon range") in got) is hit


@pytest.mark.parametrize(
    ("hgvs_p", "consequence", "item", "clause"),
    [
        ("H205L", "missense", "GENEA.008", "2c missense inside codon range (filter missense)"),
        ("H205Pfs*32", "frameshift", "GENEA.008", None),
        ("H211L", "missense", "GENEA.008", None),
        (
            "W305Cfs*12",
            "frameshift",
            "GENEA.009",
            "2c frameshift inside codon range (filter truncating)",
        ),
        (
            "R306*",
            "stop_gained",
            "GENEA.009",
            "2c stop_gained inside codon range (filter truncating)",
        ),
        ("W305C", "missense", "GENEA.009", None),
        (
            "I405T",
            "missense",
            "GENEA.010",
            "2c missense inside codon range (filter any_protein_altering)",
        ),
        ("I405=", "synonymous", "GENEA.010", None),
        ("Y502_T504del", "inframe_indel", "GENEA.011", "2c in-frame deletion inside codon range"),
        (
            "Y502_T504delinsW",
            "inframe_indel",
            "GENEA.011",
            "2c in-frame deletion inside codon range",
        ),
        ("Y502dup", "inframe_indel", "GENEA.011", None),
        ("Y702dup", "inframe_indel", "GENEA.012", "2c in-frame insertion inside codon range"),
        (
            "Y702_T703insKL",
            "inframe_indel",
            "GENEA.012",
            "2c in-frame insertion inside codon range",
        ),
        ("Y702_T703delinsKL", "inframe_indel", "GENEA.012", None),
    ],
)
def test_codon_range_takes_its_consequence_filter(
    matcher: SmallVariantMatcher, hgvs_p: str, consequence: str, item: str, clause: str | None
) -> None:
    got = items(matcher, obs(hgvs_p=hgvs_p, consequence=consequence))
    if clause is None:
        assert item not in {i for i, _ in got}
    else:
        assert (item, clause) in got


def test_codon_range_without_a_filter_matches_nothing() -> None:
    assert codon_range_clause("E102del", "inframe_indel", "100-110", "") == ""
    assert codon_range_clause("H105L", "missense", "100-110", "") == ""


def test_nucleotide_allele(matcher: SmallVariantMatcher) -> None:
    got = items(matcher, obs(pos=500, ref="c", alt="t", chrom="chr1"))
    assert ("GENEA.007", "2d nucleotide allele") in got


def test_splice_window_tiers(matcher: SmallVariantMatcher) -> None:
    acceptor = "(acceptor)"
    assert items(matcher, obs(pos=2998, consequence="intronic")) == {
        ("GENEA.006", f"2e splice canonical position {acceptor}")
    }
    assert items(matcher, obs(pos=2995)) == {
        ("GENEA.006", f"2e splice extended position {acceptor}")
    }
    assert items(matcher, obs(pos=2992)) == set()
    assert ("GENEA.006", f"2e splice window substitution, clinvar pathogenic {acceptor}") in items(
        matcher, obs(pos=2992, pathogenic=True)
    )
    assert items(matcher, obs(pos=2985, ref="ACCCCCC", alt="A", consequence="intronic")) == {
        ("GENEA.006", f"2e indel overlapping splice window {acceptor}")
    }


def test_loss_of_function_splice_window_needs_its_consequence(
    matcher: SmallVariantMatcher,
) -> None:
    got = {m.matched_table: m.item_id for m in matcher.match([obs(pos=2101)])}
    assert got == {"lof": "GENEA.lof.001"}
    assert matcher.match([obs(pos=2105)]) == []


def test_exon_and_consequence_class(matcher: SmallVariantMatcher) -> None:
    in_exon_2 = items(matcher, obs(pos=2050, consequence="stop_gained"))
    assert ("GENEA.004", "2f stop_gained in exon 2") in in_exon_2
    assert ("GENEA.005", "2g stop_gained in consequence class high_impact") in in_exon_2
    in_exon_1 = items(matcher, obs(pos=1050, consequence="stop_gained"))
    assert "GENEA.004" not in {i for i, _ in in_exon_1}
    assert items(matcher, obs(pos=2050, consequence="missense")) == set()


def test_loss_of_function_with_truncation_rule_and_policy(matcher: SmallVariantMatcher) -> None:
    (lof,) = [
        m
        for m in matcher.match([obs(pos=2050, consequence="frameshift")])
        if m.matched_table == "lof"
    ]
    assert lof.truncation_rule == "nmd_escape"
    assert lof.clause == "6 consequence frameshift in lof_consequences"
    (pathogenic,) = matcher.match([obs(pos=1050, consequence="missense", pathogenic=True)])
    assert pathogenic.clause == "6 non_truncating_policy clinvar_pathogenic"


def test_haplotype_needs_every_component_and_no_reversion(matcher: SmallVariantMatcher) -> None:
    component = obs(pos=700, ref="A", alt="G", chrom="2", symbol="GENEP", obs_id="c1")
    got = [m for m in matcher.match([component]) if m.item_id == "GENEP.hap.002"]
    assert [m.obs_id for m in got] == ["c1"]
    assert "1 carried by the hg19 reference" in got[0].clause
    reverted = obs(pos=800, ref="T", alt="C", chrom="2", symbol="GENEP", obs_id="c2")
    assert "GENEP.hap.002" not in {m.item_id for m in matcher.match([component, reverted])}


def test_readings(matcher: SmallVariantMatcher, reader: SmallReader) -> None:
    def read(call: SmallObservation) -> tuple[str, str, str]:
        r = reader.read(matcher.match([call]))
        return r.hotspot, r.assessment, r.curate

    assert read(obs(hgvs_p="V600E")) == ("Hotspot", "HOTSPOT", "GENEA V600E")
    assert read(obs(pos=1050, consequence="stop_gained")) == (
        "Warmspot",
        "HOTSPOT",
        "GENEA C-terminal truncation,GENEA loss of function",
    )
    assert read(obs(pos=1050, consequence="missense", pathogenic=True)) == (
        "",
        "HIGH",
        "GENEA loss of function",
    )
    assert read(obs(hgvs_p="E102del", consequence="inframe_indel"))[2] == (
        "GENEA loop deletions; class 2"
    )
    pharmacogenomic = obs(pos=700, ref="A", alt="G", chrom="2", symbol="GENEP")
    assert read(pharmacogenomic) == ("", "", "GENEP GENEP 700A>G,GENEP GENEP*2")
    assert read(obs(pos=1050)) == ("", "", "")


def test_symbol_normaliser(made_up_small_release: Path) -> None:
    normalise = SymbolNormaliser(read_release(made_up_small_release))
    assert [normalise(s) for s in ("GENAE", "OLDA", "GENEA", "OTHER")] == [
        "GENEA",
        "GENEA",
        "GENEA",
        "OTHER",
    ]


def test_reader_helpers() -> None:
    assert hgvsp_short("ENSP1.6:p.Val600Glu") == "V600E"
    assert hgvsp_short("p.Arg173GlyfsTer2") == "R173Gfs*2"
    assert hgvsp_short("p.Val600_Lys601delinsGlu") == "V600_K601delinsE"
    assert hgvsp_short("p.Val600%3D") == ""
    assert hgvsp_short("p.(Arg12Ter)") == "R12*"
    assert vep_consequence("splice_donor_variant&intron_variant") == "splice_canonical"
    assert vep_consequence("coding_sequence_variant") == "coding_sequence_variant"
    assert strip_version("ENST00000288602.6") == "ENST00000288602"


_PROTEIN_ALLELES = (
    "build\titem_id\tsymbol\tchr\tpos\tref\talt\n"
    "hg19\tGENEA.001\tGENEA\t1\t1060\tT\tA\n"
    "hg19\tGENEA.002\tGENEA\t1\t1030\tGG\tAC\n"
)


@pytest.fixture
def current(tmp_path: Path) -> Release:
    """The made-up release with genomic alleles, a start-codon item and all splice consequences."""
    small = MADE_UP_SMALL_RELEASE["dictionary_small_variants.tsv"]
    lof = MADE_UP_SMALL_RELEASE["dictionary_lof_items.tsv"]
    tables = {
        **MADE_UP_SMALL_RELEASE,
        "dictionary_small_variants.tsv": small
        + "GENEA.013\tGENEA\tNM_A.2\tresidue\tM1\t*\t\tstart codon\n",
        "dictionary_lof_items.tsv": lof.replace(
            "splice_canonical", "splice_canonical;splice_extended;splice_region_deletion"
        ),
        "dictionary_protein_change_alleles_hg19.tsv": _PROTEIN_ALLELES,
    }
    return read_release(write_release(tmp_path / "current", tables))


@pytest.mark.parametrize(
    ("ref", "alt", "changed"),
    [
        ("ACG", "A", (101, 102)),  # a deletion of two bases
        ("A", "ATT", (101, 100)),  # an insertion between 100 and 101
        ("ACGT", "AT", (101, 102)),  # shared bases at both ends
        ("ACG", "TT", (100, 102)),  # nothing shared
    ],
)
def test_bases_an_indel_changes(ref: str, alt: str, changed: tuple[int, int]) -> None:
    assert indel_change(100, ref, alt) == changed


@pytest.mark.parametrize(
    ("pos", "ref", "alt", "hit"),
    [
        (2101, "GT", "G", True),  # deletes the second canonical base
        (2099, "AGGT", "A", True),  # a deletion across the exon boundary
        (2101, "G", "GA", True),  # inserts between the two canonical bases
        (2102, "T", "TA", False),  # inserts beside them
        (2105, "GA", "G", False),  # further into the intron
        (2107, "T", "TT", False),
    ],
)
def test_loss_of_function_indel_must_change_a_canonical_splice_base(
    current: Release, pos: int, ref: str, alt: str, hit: bool
) -> None:
    matcher = SmallVariantMatcher(current, Build.HG19)
    got = items(matcher, obs(pos=pos, ref=ref, alt=alt, consequence="intronic"))
    clause = "2e indel changing a canonical splice position (donor)"
    assert got == ({("GENEA.lof.001", clause)} if hit else set())


def test_extended_splice_position_is_named_and_not_prefilled(current: Release) -> None:
    matcher, reader = SmallVariantMatcher(current, Build.HG19), SmallReader(current)
    extended = reader.read(matcher.match([obs(pos=2105, consequence="splice_region")]))
    assert (extended.hotspot, extended.assessment) == ("", "")
    assert extended.curate == "GENEA loss of function [extended splice position]"
    canonical = reader.read(matcher.match([obs(pos=2101, consequence="intronic")]))
    assert (canonical.assessment, canonical.curate) == ("HIGH", "GENEA loss of function")
    # ClinVar-pathogenic at the same position is a stronger match of the same item.
    both = reader.read(matcher.match([obs(pos=2105, pathogenic=True)]))
    assert (both.assessment, both.curate) == ("HIGH", "GENEA loss of function")


def test_protein_change_by_its_genomic_allele(current: Release) -> None:
    matcher, reader = SmallVariantMatcher(current, Build.HG19), SmallReader(current)
    by_allele = "2i genomic allele of the protein change"
    # Without a protein change, and on another transcript whatever its numbering says.
    assert items(matcher, obs(pos=1060, ref="T", alt="A")) == {("GENEA.001", by_allele)}
    elsewhere = obs(pos=1060, ref="T", alt="A", hgvs_p="V559E", transcript="ENSTX.1")
    (m,) = matcher.match([elsewhere])
    assert (m.clause, m.transcript_status) == (by_allele, "differs")
    assert reader.read([m]).hotspot == "Hotspot"
    # The same string at another position on another transcript is another variant.
    assert matcher.match([obs(pos=1070, hgvs_p="V600E", transcript="ENSTX.1")]) == []
    # On the declared transcript the protein change decides, once.
    assert items(matcher, obs(pos=1060, ref="T", alt="A", hgvs_p="V600E")) == {
        ("GENEA.001", "2a protein change on the declared transcript")
    }
    residue = matcher.match([obs(pos=1030, ref="GG", alt="AC")])
    assert reader.read(residue).hotspot == "Warmspot"


def test_start_codon_change_matches_an_any_change_rule_on_residue_1(current: Release) -> None:
    matcher = SmallVariantMatcher(current, Build.HG19)
    assert items(matcher, obs(hgvs_p="M1?")) == {("GENEA.013", "2b residue rule")}
    assert hgvsp_short("ENSP1.6:p.Met1?") == "M1?"

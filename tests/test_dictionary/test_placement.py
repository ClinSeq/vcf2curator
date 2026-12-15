"""Tests for breakend placement on Dictionary genes and partner genes."""

from __future__ import annotations

from pathlib import Path

import pytest

from conftest import MADE_UP_RELEASE, write_release
from vcf2curator.dictionary import Build, Placer, read_partner_models, read_release


@pytest.fixture
def placer(made_up_release: Path, made_up_partners: Path) -> Placer:
    return Placer(read_release(made_up_release), Build.HG19, read_partner_models(made_up_partners))


def _labels(placer: Placer, chrom: str, pos: int) -> list[tuple[str, str, str]]:
    return [(p.label, p.phase, p.placed_by) for p in placer.place(chrom, pos)]


def test_breakend_on_declared_exon_and_intron(placer: Placer) -> None:
    assert _labels(placer, "1", 1050) == [("GENEA ex1", "", "release")]
    assert _labels(placer, "1", 1500) == [("GENEA int1", "1", "release")]
    # An exon of another transcript is not counted; the declared intron holds the position.
    assert _labels(placer, "1", 3050) == [("GENEA int2", "2", "release")]


def test_model_number_where_the_declared_number_is_empty(placer: Placer) -> None:
    assert _labels(placer, "1", 4050) == [("GENEA exm4", "", "release")]


def test_every_gene_holding_the_breakend_in_table_order(placer: Placer) -> None:
    assert [p.label for p in placer.place("1", 4800)] == ["GENEA", "GENEB"]
    assert [p.label for p in placer.place("chr1", 5550)] == ["GENEB ex1"]


def test_nothing_outside_genes(placer: Placer) -> None:
    assert placer.place("1", 200) == []
    assert placer.place("5", 1050) == []


def test_partner_genes_only_where_no_release_gene_holds_the_breakend(placer: Placer) -> None:
    # Intron 1 of GENEC: phase is the coding length of exon 1 modulo 3.
    assert _labels(placer, "2", 11000) == [("GENEC int1", "2", "partner_model")]
    assert _labels(placer, "2", 12050) == [("GENEC ex2", "", "partner_model")]
    # GENEA is in both; the release's placement is kept.
    assert _labels(placer, "1", 1050) == [("GENEA ex1", "", "release")]


def test_partner_gene_numbered_on_its_own_hg19_model(placer: Placer) -> None:
    assert _labels(placer, "3", 31000) == [("GENED intm1", "2", "partner_model")]


def test_hg38_numbering(made_up_release: Path, made_up_partners: Path) -> None:
    p38 = Placer(read_release(made_up_release), Build.HG38, read_partner_models(made_up_partners))
    assert _labels(p38, "1", 1500) == [("GENEA int1", "1", "release")]
    assert [p.label for p in p38.place("3", 31000)] == ["GENED int1"]


def test_without_partner_tables(made_up_release: Path) -> None:
    p = Placer(read_release(made_up_release), Build.HG19)
    assert p.place("2", 11000) == []


def test_release_gene_without_coordinates_is_placed_on_the_partner_tables(
    made_up_release: Path, made_up_partners: Path
) -> None:
    loci = made_up_release / "dictionary_gene_loci_hg19.tsv"
    loci.write_text(loci.read_text() + "GENEC\tHGNC:3\t\t\t\t\n")
    p = Placer(
        read_release(made_up_release, verify=False),
        Build.HG19,
        read_partner_models(made_up_partners),
    )
    assert _labels(p, "2", 11000) == [("GENEC int1", "2", "partner_model")]


def test_stretch_upstream_of_a_locus(tmp_path: Path) -> None:
    loci = (
        "symbol\thgnc_id\tchr\tstart\tend\tstrand\tupstream_start\tupstream_end\n"
        "GENEA\tHGNC:1\t1\t1000\t5000\t+\t800\t999\n"
        "GENEB\tHGNC:2\t1\t4500\t6000\t-\t\t\n"
    )
    tables = {**MADE_UP_RELEASE, "dictionary_gene_loci_hg19.tsv": loci}
    placer = Placer(read_release(write_release(tmp_path / "r", tables)), Build.HG19)
    assert _labels(placer, "1", 900) == [("GENEA", "", "release")]
    assert _labels(placer, "1", 799) == []
    assert _labels(placer, "1", 6001) == []

"""Tests for the bundled reference files."""

from __future__ import annotations

from typing import get_args

import pytest

from vcf2curator.annotations.cgc import load_cgc, load_cgc_by_symbol
from vcf2curator.annotations.curation import load_curation
from vcf2curator.annotations.hotspot import load_hotspot
from vcf2curator.annotations.intervals import load_bed, overlapping_names
from vcf2curator.resources.reference import (
    DEFAULT_CGC,
    DEFAULT_CURATION,
    DEFAULT_EXONS,
    DEFAULT_GENES,
    DEFAULT_HOTSPOT_INDEL,
    DEFAULT_HOTSPOT_SNV,
    ReferenceName,
    default_label,
    reference_path,
)


@pytest.mark.parametrize("name", get_args(ReferenceName))
def test_bundled_files_exist(name: ReferenceName) -> None:
    path = reference_path(name)
    assert path.is_file()
    assert path.parent.name == "reference"
    assert path.name in default_label(name)


def test_cgc_loads() -> None:
    by_id = load_cgc(DEFAULT_CGC)
    assert by_id["ENSG00000157764"] == ("ONCO", "BRAF")
    assert load_cgc_by_symbol(DEFAULT_CGC)["BRCA1"] == "TSG"


def test_hotspots_load() -> None:
    snv = load_hotspot(DEFAULT_HOTSPOT_SNV, "snv")
    indel = load_hotspot(DEFAULT_HOTSPOT_INDEL, "indel")
    assert {"gene", "hgvsp", "amino_acid_position", "genomic_position"} <= set(snv.columns)
    assert {"gene", "hgvsp", "start_aa", "end_aa"} <= set(indel.columns)
    assert len(snv) > 0 and len(indel) > 0


def test_curation_loads() -> None:
    curation = load_curation(DEFAULT_CURATION)
    assert list(curation.columns) == ["prefix", "gene", "type", "comment"]
    assert set(curation["type"]) == {"somatic", "germline"}


def test_genes_bed_loads() -> None:
    genes = load_bed(DEFAULT_GENES, require_name=True)
    assert "BRCA1" in overlapping_names(genes, "17", 41_200_000, 41_250_000)


def test_exons_bed_loads_merged_and_sorted() -> None:
    exons = load_bed(DEFAULT_EXONS)
    for intervals in exons.values():
        starts = [i.start for i in intervals]
        assert starts == sorted(starts)
        # Merged: no interval overlaps or touches the next one.
        assert all(a.end < b.start for a, b in zip(intervals, intervals[1:], strict=False))

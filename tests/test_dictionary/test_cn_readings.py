"""Tests for the AMP and HOMDEL candidates of a copy-number segment."""

from __future__ import annotations

from pathlib import Path

import pytest

from vcf2curator.dictionary import Build, read_release
from vcf2curator.dictionary.cn_match import SegmentMatcher
from vcf2curator.dictionary.cn_readings import cn_reading
from vcf2curator.dictionary.provisional import AMP_MAX_SEGMENT, HOMDEL_MAX_SEGMENT


@pytest.fixture
def matcher(made_up_cn_release: Path) -> SegmentMatcher:
    return SegmentMatcher(read_release(made_up_cn_release), Build.HG19)


def test_amp_lists_amplification_genes_and_regions_in_genomic_order(
    matcher: SegmentMatcher,
) -> None:
    assert cn_reading(matcher, "1", 800, 1050, 0.1) == "AMP: GENEA_upstream_enhancer GENEA"


def test_homdel_lists_loss_of_function_and_homozygous_deletion_genes(
    matcher: SegmentMatcher,
) -> None:
    assert cn_reading(matcher, "1", 1500, 2500, -0.1) == "HOMDEL: GENEA"
    # Between exons, and over a loss region only: nothing.
    assert cn_reading(matcher, "1", 1200, 1800, -0.1) == ""
    assert cn_reading(matcher, "1", 6100, 6200, -0.1) == ""


def test_homdel_points_to_an_intragenic_deletion_from_any_named_exon(
    matcher: SegmentMatcher,
) -> None:
    # One named exon only, and reaching both neighbouring exons.
    assert cn_reading(matcher, "1", 5320, 5330, -0.4) == "HOMDEL: GENEB(ex2-3)"
    assert cn_reading(matcher, "1", 5100, 5800, -0.4) == "HOMDEL: GENEB(ex2-3)"


def test_no_list_at_log2_zero(matcher: SegmentMatcher) -> None:
    assert cn_reading(matcher, "1", 800, 1050, 0.0) == ""
    assert cn_reading(matcher, "1", 800, 1050, None) == ""


def test_segment_length_bounds(matcher: SegmentMatcher) -> None:
    assert cn_reading(matcher, "1", 1, AMP_MAX_SEGMENT, 0.5).startswith("AMP: ")
    assert cn_reading(matcher, "1", 1, AMP_MAX_SEGMENT + 1, 0.5) == ""
    assert cn_reading(matcher, "1", 1, HOMDEL_MAX_SEGMENT, -0.5) == "HOMDEL: GENEA GENEB(ex2-3)"
    assert cn_reading(matcher, "1", 1, HOMDEL_MAX_SEGMENT + 1, -0.5) == ""

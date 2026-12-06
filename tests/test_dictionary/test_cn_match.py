"""Tests for copy-number segment matching against a made-up release."""

from __future__ import annotations

from pathlib import Path

import pytest

from vcf2curator.dictionary import Build, read_release
from vcf2curator.dictionary.cn_match import CnSegment, SegmentMatcher, events_for_log2


@pytest.fixture
def matcher(made_up_cn_release: Path) -> SegmentMatcher:
    return SegmentMatcher(read_release(made_up_cn_release), Build.HG19)


def _entries(matcher: SegmentMatcher, start: int, end: int, events: tuple[str, ...]) -> list[str]:
    segments = [CnSegment("s", "chr1", start, end, e) for e in events]
    return list(dict.fromkeys(m.entry for m in matcher.match(segments)))


def test_events_follow_the_log2_sign() -> None:
    assert events_for_log2(0.4) == ("amplification", "gain")
    assert events_for_log2(-0.4) == ("loss", "deletion", "homozygous_deletion")
    assert events_for_log2(0.0) == ()
    assert events_for_log2(None) == ()


def test_gain_over_exons_and_an_enhancer(matcher: SegmentMatcher) -> None:
    assert _entries(matcher, 800, 1050, events_for_log2(0.5)) == [
        "GENEA amplification",
        "GENEA upstream enhancer amplification",
    ]


def test_loss_over_coding_exons(matcher: SegmentMatcher) -> None:
    assert _entries(matcher, 1500, 2500, events_for_log2(-0.5)) == [
        "GENEA loss of function",
        "GENEA homozygous_deletion",
    ]
    # A loss between exons reaches no exon.
    assert _entries(matcher, 1200, 1800, events_for_log2(-0.5)) == []


def test_intragenic_deletion_needs_both_named_exons_and_no_neighbour(
    matcher: SegmentMatcher,
) -> None:
    assert _entries(matcher, 5200, 5600, ("loss",)) == ["GENEB exons 2-3 deletion"]
    # Reaches neighbouring exon 4 (5100-5150).
    assert _entries(matcher, 5120, 5600, ("loss",)) == []
    # Covers exon 3 only.
    assert _entries(matcher, 5200, 5400, ("loss",)) == []
    # A gain never reads as a deletion.
    assert _entries(matcher, 5200, 5600, ("gain",)) == []


def test_regions_by_overlap_but_never_arm_or_allelic_rows(matcher: SegmentMatcher) -> None:
    # The band name already names its event.
    assert _entries(matcher, 6100, 6200, events_for_log2(-0.3)) == ["1p99 loss"]
    # The arm row (1p loss) and the allelic-imbalance row overlap but are not listed.
    assert _entries(matcher, 20000, 30000, events_for_log2(-0.3)) == []

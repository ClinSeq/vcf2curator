"""Tests for the provisional thresholds against caller noise."""

from __future__ import annotations

from pathlib import Path

import pytest

from vcf2curator.dictionary import Build, Placer, SvMatcher, SvObservation, read_release, withhold
from vcf2curator.dictionary.provisional import (
    GENERIC_WINDOW_MIN_SUPPORT,
    SHORT_INVERSION_MAX_LENGTH,
)


@pytest.fixture
def matcher(made_up_release: Path) -> SvMatcher:
    release = read_release(made_up_release)
    return SvMatcher(release, Placer(release, Build.HG19))


def _kept(
    matcher: SvMatcher, p1: tuple[str, int], p2: tuple[str, int], sv_type: str, support: int
) -> list[str]:
    obs = SvObservation("o", p1[0], p1[1], p2[0], p2[1], sv_type, False)
    length = abs(p2[1] - p1[1]) if p1[0] == p2[0] else None
    kept = withhold(
        matcher.match([obs]),
        sv_type=sv_type,
        length=length,
        support=support,
        generic_windows=matcher.generic_windows,
    )
    return [m.matched_table for m in kept]


def test_generic_windows_are_the_any_partner_items(matcher: SvMatcher) -> None:
    assert matcher.generic_windows == frozenset({"GENEB.flank.001"})


def test_short_inversion_gives_no_loss_of_function(matcher: SvMatcher) -> None:
    short = 1050 + SHORT_INVERSION_MAX_LENGTH - 60
    assert _kept(matcher, ("1", 1050), ("1", short), "inversion", 30) == []
    longer = 1050 + SHORT_INVERSION_MAX_LENGTH
    assert _kept(matcher, ("1", 1050), ("1", longer), "inversion", 30) == ["lof"]
    # A deletion of the same length keeps its reading.
    assert _kept(matcher, ("1", 1050), ("1", short), "deletion", 30) == ["lof"]


def test_translocation_gives_no_loss_of_function(matcher: SvMatcher) -> None:
    assert _kept(matcher, ("1", 1500), ("2", 11000), "translocation", 30) == []


def test_any_partner_window_needs_support(matcher: SvMatcher) -> None:
    below = GENERIC_WINDOW_MIN_SUPPORT - 1
    assert _kept(matcher, ("1", 6500), ("2", 11000), "translocation", below) == []
    floor = GENERIC_WINDOW_MIN_SUPPORT
    assert _kept(matcher, ("1", 6500), ("2", 11000), "translocation", floor) == ["svs"]

"""Provisional thresholds against caller noise in the Dictionary reading.

The Dictionary match is computed in full; these fixed thresholds then withhold matches
that are, on panel data, mostly technical. They are screening bounds for the Curator
table, not Dictionary semantics.
"""

from __future__ import annotations

from collections.abc import Collection, Sequence

from vcf2curator.dictionary.sv_match import SvMatch

PREFILL_MIN_SUPPORT = 10
"""ASSESSMENT is prefilled only on events with at least this many supporting reads."""

SHORT_INVERSION_MAX_LENGTH = 1000
"""An inversion shorter than this (bp) gives no loss-of-function reading."""

GENERIC_WINDOW_MIN_SUPPORT = 10
"""A flank-window match with any partner needs at least this many supporting reads."""

AMP_MAX_SEGMENT = 20_000_000
"""A copy-number segment longer than this (bp) lists no amplification candidates."""

HOMDEL_MAX_SEGMENT = 10_000_000
"""A copy-number segment longer than this (bp) lists no homozygous-deletion candidates."""


def withhold(
    matches: Sequence[SvMatch],
    *,
    sv_type: str,
    length: int | None,
    support: int,
    generic_windows: Collection[str],
) -> list[SvMatch]:
    """The matches kept after the provisional thresholds.

    Args:
        matches: The event's Dictionary matches.
        sv_type: ``deletion``, ``duplication``, ``inversion``, ``insertion`` or
            ``translocation``.
        length: Distance between the breakends on one chromosome, else ``None``.
        support: Supporting read count.
        generic_windows: Item ids of flank-window items whose partner is any locus.

    Returns:
        The matches that pass: no loss of function from a translocation or from an
        inversion shorter than ``SHORT_INVERSION_MAX_LENGTH``, and no any-partner
        flank-window match below ``GENERIC_WINDOW_MIN_SUPPORT`` reads.
    """
    short_inversion = (
        sv_type == "inversion" and length is not None and length < SHORT_INVERSION_MAX_LENGTH
    )
    no_lof = sv_type == "translocation" or short_inversion
    kept = []
    for m in matches:
        if m.matched_table == "lof" and no_lof:
            continue
        if m.item_id in generic_windows and support < GENERIC_WINDOW_MIN_SUPPORT:
            continue
        kept.append(m)
    return kept

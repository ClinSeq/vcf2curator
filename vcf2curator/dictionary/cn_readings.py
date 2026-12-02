"""The genes a curator may review on a copy-number segment.

Not a call: a segment with log2 above 0 lists the genes and regions that could be
curated as an amplification (``AMP: KRAS MYC``), one with log2 below 0 the genes that
could be curated as a homozygous deletion (``HOMDEL: CDKN2A PTEN EGFR(ex2-7)``):
homozygous-deletion and loss-of-function genes, and intragenic-deletion items any of
whose named exons the segment overlaps. Segments longer than the provisional bounds
list nothing. Entries are in genomic order, separated by spaces.
"""

from __future__ import annotations

from vcf2curator.dictionary.cn_match import CnSegment, SegmentMatcher
from vcf2curator.dictionary.provisional import AMP_MAX_SEGMENT, HOMDEL_MAX_SEGMENT


def _join(head: str, hits: list[tuple[int, str]]) -> str:
    labels = list(dict.fromkeys(label for _, label in sorted(hits)))
    return f"{head}: {' '.join(labels)}" if labels else ""


def cn_reading(
    matcher: SegmentMatcher, chrom: str, start: int, end: int, log2: float | None
) -> str:
    """The AMP or HOMDEL candidates of one segment, or empty."""
    length = end - start + 1
    if log2 is None or log2 == 0:
        return ""
    if log2 > 0:
        if length > AMP_MAX_SEGMENT:
            return ""
        matches = matcher.match([CnSegment("s", chrom, start, end, "amplification")])
        hits = [
            (m.position, m.symbol.replace(" ", "_"))
            for m in matches
            if m.matched_table in ("cnv", "regions")
        ]
        return _join("AMP", hits)
    if length > HOMDEL_MAX_SEGMENT:
        return ""
    segments = [CnSegment("s", chrom, start, end, e) for e in ("homozygous_deletion", "deletion")]
    hits = [
        (m.position, m.symbol) for m in matcher.match(segments) if m.matched_table in ("cnv", "lof")
    ]
    hits += matcher.deletions_touched(chrom, start, end)
    return _join("HOMDEL", hits)

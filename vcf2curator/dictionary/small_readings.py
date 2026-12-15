"""HOTSPOT, ASSESSMENT and CURATE of a small variant from its Dictionary matches.

HOTSPOT is ``Hotspot`` for an exact match (protein change, also by its genomic allele, or
nucleotide allele) and ``Warmspot`` for a rule match (residue, codon range, splice window,
exon with consequence filter, consequence class) of a small-variant item, never from a
loss-of-function item or an item of a pharmacogenomic gene (a gene with star-allele
haplotypes). ASSESSMENT is ``HOTSPOT`` when HOTSPOT is set, else ``HIGH`` when a
loss-of-function item matched by more than an extended splice position. CURATE lists
``<symbol> <label>`` per small-variant item (its spec when the label is empty) and
``<symbol> loss of function`` per loss-of-function item, followed by
``[extended splice position]`` when nothing stronger matched it.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

from vcf2curator.dictionary.release import Release
from vcf2curator.dictionary.small_match import SmallMatch
from vcf2curator.dictionary.sv_match import _records
from vcf2curator.exceptions import MissingAnnotationError

_EXACT = ("2a", "2d")
_RULE = ("2b", "2c", "2e", "2f", "2g")
_GENOMIC = "2i"
_EXTENDED = "2e splice extended position"


@dataclass(frozen=True)
class SmallReading:
    """The Curator fields of one small variant.

    Attributes:
        hotspot: ``Hotspot``, ``Warmspot`` or empty.
        assessment: ``HOTSPOT``, ``HIGH`` or empty.
        curate: Entries joined by ``,``.
    """

    hotspot: str
    assessment: str
    curate: str


class SmallReader:
    """Turns matches into Curator fields.

    Args:
        release: The Dictionary release the matches came from.
    """

    def __init__(self, release: Release) -> None:
        self._items = {it["item_id"]: it for it in _records(release.table("small_variants"))}
        try:
            reference = _records(release.table("haplotype_reference"))
        except MissingAnnotationError:
            reference = []
        self.pharmacogenomic = frozenset(r["symbol"] for r in reference)

    def _exact(self, m: SmallMatch) -> bool:
        if m.clause.startswith(_GENOMIC):
            return self._items.get(m.item_id, {}).get("spec_type") == "exact_aa"
        return m.clause.startswith(_EXACT)

    def _entry(self, m: SmallMatch, strong: frozenset[str]) -> str:
        if m.matched_table == "lof":
            text = f"{m.symbol} loss of function"
            if m.item_id not in strong:
                text += " [extended splice position]"
        else:
            it = self._items.get(m.item_id, {})
            text = f"{m.symbol} {it.get('label') or it.get('spec', m.item_id)}"
        return text.replace(",", ";")

    def read(self, matches: Sequence[SmallMatch]) -> SmallReading:
        """The fields of one call from its matches."""
        own = [
            m
            for m in matches
            if m.matched_table == "small_variants" and m.symbol not in self.pharmacogenomic
        ]
        if any(self._exact(m) for m in own):
            hotspot = "Hotspot"
        elif any(m.clause.startswith((*_RULE, _GENOMIC)) for m in own):
            hotspot = "Warmspot"
        else:
            hotspot = ""
        strong = frozenset(
            m.item_id
            for m in matches
            if m.matched_table == "lof" and not m.clause.startswith(_EXTENDED)
        )
        assessment = "HOTSPOT" if hotspot else ("HIGH" if strong else "")
        curate = ",".join(dict.fromkeys(self._entry(m, strong) for m in matches))
        return SmallReading(hotspot, assessment, curate)

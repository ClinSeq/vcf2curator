"""Match small variants to Dictionary items.

A port of the Dictionary client's small-variant matching (client 0.9.1): protein change,
residue rule and codon range with its consequence filter on the declared transcript (or,
with the relaxed policy, a differing one); genomic allele of a protein change, whatever
the transcript; nucleotide allele; splice window; exon with consequence filter;
consequence class; loss-of-function consequence or ClinVar-pathogenic policy; haplotype
(every component among the calls passed together). No threshold is applied here.
"""

from __future__ import annotations

import os
import re
from collections.abc import Sequence
from dataclasses import dataclass

from vcf2curator.dictionary.placement import Build, norm_chrom
from vcf2curator.dictionary.release import Release
from vcf2curator.dictionary.sv_match import _records
from vcf2curator.exceptions import MissingAnnotationError

TRUNCATING = ("stop_gained", "frameshift")

VEP_TO_DICTIONARY = {
    "stop_gained": "stop_gained",
    "frameshift_variant": "frameshift",
    "start_lost": "start_lost",
    "stop_lost": "stop_lost",
    "splice_donor_variant": "splice_canonical",
    "splice_acceptor_variant": "splice_canonical",
    "inframe_insertion": "inframe_indel",
    "inframe_deletion": "inframe_indel",
    "missense_variant": "missense",
    "synonymous_variant": "synonymous",
    "splice_region_variant": "splice_region",
    "splice_donor_5th_base_variant": "splice_region",
    "splice_donor_region_variant": "splice_region",
    "splice_polypyrimidine_tract_variant": "splice_region",
    "intron_variant": "intronic",
    "5_prime_UTR_variant": "non_coding",
    "3_prime_UTR_variant": "non_coding",
    "upstream_gene_variant": "non_coding",
    "downstream_gene_variant": "non_coding",
    "intergenic_variant": "non_coding",
    "non_coding_transcript_exon_variant": "non_coding",
    "non_coding_transcript_variant": "non_coding",
    "regulatory_region_variant": "non_coding",
    "TF_binding_site_variant": "non_coding",
}

_AA3 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V", "Sec": "U",
    "Pyl": "O", "Xaa": "X", "Ter": "*",
}  # fmt: skip


def vep_consequence(consequence: str) -> str:
    """The Dictionary's term for a VEP consequence; the first ``&``-joined term decides."""
    first = consequence.split("&")[0]
    return VEP_TO_DICTIONARY.get(first, first)


def hgvsp_short(hgvsp: str) -> str:
    """One-letter protein change: ``ENSP1:p.Val600Glu`` -> ``V600E``; synonymous -> ``""``."""
    s = re.sub(r"^[^:]*:", "", hgvsp)
    s = s.removeprefix("p.").replace("%3D", "=")
    s = re.sub(r"[()]", "", s)
    for three, one in _AA3.items():
        s = s.replace(three, one)
    return "" if s in ("?", "=") or s.endswith("=") else s


def strip_version(transcript: str) -> str:
    """Transcript identifier without its version suffix."""
    return re.sub(r"\.[0-9]+$", "", transcript)


def consequence_filter_terms(cls: str) -> tuple[str, ...]:
    """Terms of a consequence filter class.

    ``truncating``, ``any_protein_altering``, ``high_impact``, or a ``;``-separated list of terms.
    """
    if cls == "truncating":
        return ("stop_gained", "frameshift", "splice_canonical")
    if cls == "any_protein_altering":
        return (
            "missense",
            "inframe_indel",
            "stop_gained",
            "frameshift",
            "start_lost",
            "stop_lost",
        )
    if cls == "high_impact":
        return (
            "stop_gained",
            "frameshift",
            "splice_canonical",
            "start_lost",
            "splice_region_deletion",
        )
    return tuple(t for t in cls.split(";") if t) if cls else ()


def _num(value: str) -> int | None:
    try:
        return int(float(value))
    except ValueError:
        return None


_IN_FRAME_FILTERS = ("inframe_indel", "inframe_deletion", "inframe_insertion")


def codon_range_clause(hp: str, consequence: str, spec: str, cls: str) -> str:
    """Clause 2c for a codon-range item, or ``""`` when the variant does not match.

    A variant matches when it is of the item's filter class and its affected codons lie inside
    the range. The in-frame classes are read from the protein change: ``inframe_deletion``
    removes more residues than it inserts, ``inframe_insertion`` the reverse, ``inframe_indel``
    either. Every other class is read from the annotated consequence.

    Args:
        hp: one-letter protein change without ``p.``, stop written ``X``.
        consequence: the observation's consequence in the Dictionary's terms.
        spec: the item's range, ``lo-hi``.
        cls: the item's consequence filter.
    """
    lo, hi = _num(spec.split("-")[0]), _num(spec.split("-")[-1])
    if cls in _IN_FRAME_FILTERS:
        if not re.search(r"del|dup|ins", hp) or "fs" in hp:
            return ""
        p1 = _num(re.sub(r"[^0-9]", "", hp.split("_")[0]))
        if "_" in hp:
            tail = re.sub(r"(del|dup|ins|delins).*$", "", re.sub(r"^[^_]*_", "", hp))
            p2 = _num(re.sub(r"[^0-9]", "", tail))
        else:
            p2 = p1
        if p1 is None or p2 is None or lo is None or hi is None or lo > p1 or hi < p2:
            return ""
        if cls == "inframe_indel":
            return "2c in-frame indel inside codon range"
        span = p2 - p1 + 1
        n_del = span if "del" in hp else 0
        if "dup" in hp:
            n_ins = span
        elif "ins" in hp:
            n_ins = len(re.sub(r"[^A-Z]", "", re.sub(r"^.*ins", "", hp)))
        else:
            n_ins = 0
        if cls == "inframe_deletion" and n_ins < n_del:
            return "2c in-frame deletion inside codon range"
        if cls == "inframe_insertion" and n_ins > n_del:
            return "2c in-frame insertion inside codon range"
        return ""
    if consequence not in consequence_filter_terms(cls):
        return ""
    first = re.match(r"[^0-9]*([0-9]+)", hp)
    p1 = _num(first.group(1)) if first else None
    if "_" in hp:
        last = re.match(r"[^_]*_[^0-9]*([0-9]+)", hp)
        p2 = _num(last.group(1)) if last else None
    else:
        p2 = p1
    if p1 is None or p2 is None or lo is None or hi is None or lo > p1 or hi < p2:
        return ""
    return f"2c {consequence} inside codon range (filter {cls})"


def indel_change(pos: int, ref: str, alt: str) -> tuple[int, int]:
    """First and last reference base an indel changes.

    The bases the alleles share at their start, then at their end, are set aside. The last
    base before the first means an insertion between the two.
    """
    ref, alt = ref.upper(), alt.upper()
    head = len(os.path.commonprefix([ref, alt]))
    tail = len(os.path.commonprefix([ref[head:][::-1], alt[head:][::-1]]))
    return pos + head, pos + len(ref) - 1 - tail


def _changes_canonical(window: dict[str, str], first: int, last: int) -> bool:
    """Whether an indel deletes or replaces a canonical base, or inserts between the two."""
    c1, c2 = _num(window["canonical_1"]), _num(window["canonical_2"])
    if c1 is None or c2 is None:
        return False
    if last >= first:
        return first <= c1 <= last or first <= c2 <= last
    return min(c1, c2) == last and max(c1, c2) == first


@dataclass(frozen=True)
class SmallObservation:
    """One small-variant call, in the Dictionary's terms.

    Attributes:
        obs_id: The call's identifier.
        chrom: Chromosome, with or without ``chr``.
        pos: First base.
        ref: Reference allele.
        alt: Alternate allele.
        symbol: Normalised gene symbol.
        transcript: Transcript the call was annotated on (version optional).
        hgvs_p: One-letter protein change, ``p.`` optional.
        consequence: Consequence in the Dictionary's terms.
        clinvar_pathogenic: Whether ClinVar calls the variant pathogenic.
    """

    obs_id: str
    chrom: str
    pos: int
    ref: str
    alt: str
    symbol: str
    transcript: str
    hgvs_p: str
    consequence: str
    clinvar_pathogenic: bool


@dataclass(frozen=True)
class SmallMatch:
    """One Dictionary item a call matched.

    Attributes:
        obs_id: The call.
        matched_table: ``small_variants`` or ``lof``.
        item_id: The item.
        symbol: The item's gene.
        clause: The rule that matched.
        truncation_rule: Positional truncation rule covering a truncating call, if any.
        transcript_status: ``declared``, ``equivalent`` or ``differs`` for protein-level rules.
    """

    obs_id: str
    matched_table: str
    item_id: str
    symbol: str
    clause: str
    truncation_rule: str = ""
    transcript_status: str = ""


class SymbolNormaliser:
    """Maps gene symbols to the release's current symbols (corrections, then aliases)."""

    def __init__(self, release: Release) -> None:
        genes = _records(release.table("genes"))
        try:
            corrections = _records(release.table("symbol_corrections"))
        except MissingAnnotationError:
            corrections = []
        self._known = {g["symbol"] for g in genes}
        self._corrected = {c["input_symbol"]: c["corrected_symbol"] for c in corrections}
        self._alias: dict[str, str] = {}
        for col in ("input_symbols", "prev_symbols", "aliases"):
            for g in genes:
                for a in g.get(col, "").split("|"):
                    if a and a not in self._alias:
                        self._alias[a] = g["symbol"]

    def __call__(self, symbol: str) -> str:
        """The release symbol for ``symbol``, or ``symbol`` unchanged."""
        out = self._corrected.get(symbol, symbol)
        return out if out in self._known else self._alias.get(out, out)


class SmallVariantMatcher:
    """Matches small-variant calls on one build.

    Args:
        release: The Dictionary release.
        build: Genome build of the calls.
        relaxed: Let protein-level rules match on a differing transcript.
    """

    def __init__(self, release: Release, build: Build, relaxed: bool = True) -> None:
        self.build = build
        self.relaxed = relaxed
        items = _records(release.table("small_variants"))
        self._items = {it["item_id"]: it for it in items}
        self._sv_by: dict[str, list[dict[str, str]]] = {}
        for it in items:
            self._sv_by.setdefault(it["symbol"], []).append(it)
        lofs = _records(release.table("lof_items"))
        self._lof = {it["item_id"]: it for it in lofs}
        self._lof_by: dict[str, list[dict[str, str]]] = {}
        for it in lofs:
            self._lof_by.setdefault(it["symbol"], []).append(it)
        self._nt: dict[tuple[str, int, str, str], list[str]] = {}
        for r in _records(release.table(f"nucleotide_alleles_{build}")):
            p = _num(r["pos"])
            if p is not None:
                key = (norm_chrom(r["chr"]), p, r["ref"].upper(), r["alt"].upper())
                self._nt.setdefault(key, []).append(r["item_id"])
        # Genomic alleles of the protein-change and residue items; older releases list none.
        self._protein_alleles: dict[tuple[str, int, str, str], list[str]] = {}
        try:
            alleles = _records(release.table(f"protein_change_alleles_{build}"))
        except MissingAnnotationError:
            alleles = []
        for r in alleles:
            p = _num(r["pos"])
            if p is not None:
                key = (norm_chrom(r["chr"]), p, r["ref"].upper(), r["alt"].upper())
                self._protein_alleles.setdefault(key, []).append(r["item_id"])
        self._has_alleles = {r["item_id"] for r in alleles}
        self._splice: dict[str, list[dict[str, str]]] = {}
        for r in _records(release.table(f"splice_regions_{build}")):
            self._splice.setdefault(r["symbol"], []).append(r)
        self._exons = _records(release.table(f"exons_{build}"))
        self._item_exons: dict[str, list[tuple[str, int, int]]] = {}
        self._trunc = _records(release.table(f"lof_truncation_rules_{build}"))
        self._genes = _records(release.table("genes"))
        self._aliases: dict[str, set[str]] = {}
        try:
            self._haplotypes = _records(release.table(f"haplotype_alleles_{build}"))
        except MissingAnnotationError:
            self._haplotypes = []

    # -- transcripts ------------------------------------------------------

    def _transcript_aliases(self, declared: str) -> set[str]:
        tx = strip_version(declared)
        if tx in self._aliases:
            return self._aliases[tx]
        out = {tx} if tx else set()
        if tx:
            for e in self._exons:
                if strip_version(e["refseq_equivalent"]) == tx:
                    out.add(strip_version(e["transcript_id"]))
                if strip_version(e["transcript_id"]) == tx:
                    out.add(strip_version(e["refseq_equivalent"]))
            if self.build is Build.HG38:
                for g in self._genes:
                    if strip_version(g["mane_refseq"]) == tx:
                        out.add(strip_version(g["mane_ensembl"]))
                    if strip_version(g["mane_ensembl"]) == tx:
                        out.add(strip_version(g["mane_refseq"]))
        out.discard("")
        self._aliases[tx] = out
        return out

    def transcript_status(self, observed: str, declared: str) -> str:
        """``none``, ``declared``, ``equivalent`` or ``differs``."""
        o, d = strip_version(observed), strip_version(declared)
        if not o:
            return "none"
        if o == d:
            return "declared"
        return "equivalent" if o in self._transcript_aliases(declared) else "differs"

    # -- matching ---------------------------------------------------------

    def match(self, observations: Sequence[SmallObservation]) -> list[SmallMatch]:
        """All matches of ``observations``, taken as the calls of one sample, without duplicates."""
        out: list[SmallMatch] = []
        for obs in observations:
            out += self._match_one(obs)
        out += self._haplotype_matches(observations)
        return list(dict.fromkeys(out))

    def _emit(
        self, obs: SmallObservation, table: str, item_id: str, clause: str, **kw: str
    ) -> SmallMatch:
        it = (self._lof if table == "lof" else self._items).get(item_id, {})
        return SmallMatch(obs.obs_id, table, item_id, it.get("symbol", ""), clause, **kw)

    def _match_one(self, r: SmallObservation) -> list[SmallMatch]:
        out: list[SmallMatch] = []
        cand = self._sv_by.get(r.symbol, [])
        hp = re.sub(r"Ter|[*]", "X", r.hgvs_p.removeprefix("p."))
        substitution = len(r.ref) == len(r.alt) and 1 <= len(r.ref) <= 3
        if hp:
            out += self._protein(r, hp, cand, substitution)
        key = (norm_chrom(r.chrom), r.pos, r.ref.upper(), r.alt.upper())
        if substitution:
            out += self._genomic_allele(r, key, {m.item_id for m in out})
        for sid in dict.fromkeys(self._nt.get(key, [])):
            out.append(self._emit(r, "small_variants", sid, "2d nucleotide allele"))
        out += self._splice_windows(r)
        out += self._exon_and_class(r, cand)
        out += self._loss_of_function(r)
        return out

    def _genomic_allele(
        self, r: SmallObservation, key: tuple[str, int, str, str], matched: set[str]
    ) -> list[SmallMatch]:
        """Clause 2i, for the items the protein change did not match already."""
        out = []
        for sid in dict.fromkeys(self._protein_alleles.get(key, [])):
            if sid in matched or sid not in self._items:
                continue
            ts = self.transcript_status(r.transcript, self._items[sid]["transcript"])
            clause = "2i genomic allele of the protein change"
            out.append(self._emit(r, "small_variants", sid, clause, transcript_status=ts))
        return out

    def _protein(
        self, r: SmallObservation, hp: str, cand: list[dict[str, str]], substitution: bool
    ) -> list[SmallMatch]:
        out = []
        for it in cand:
            ts = self.transcript_status(r.transcript, it["transcript"])
            if not (ts in ("declared", "equivalent") or (self.relaxed and ts == "differs")):
                continue
            # Another transcript numbers the protein differently: the listed alleles decide.
            if ts == "differs" and substitution and it["item_id"] in self._has_alleles:
                continue
            sfx = " (transcript differs)" if ts == "differs" else ""
            kind = it["spec_type"]
            if kind == "exact_aa" and re.sub(r"Ter|[*]", "X", it["spec"]) == hp:
                clause = "2a protein change on the declared transcript"
            elif kind == "residue" and self._residue(hp, it):
                clause = "2b residue rule"
            elif kind == "codon_range":
                clause = codon_range_clause(hp, r.consequence, it["spec"], it["consequence_filter"])
                if not clause:
                    continue
            else:
                continue
            out.append(
                self._emit(r, "small_variants", it["item_id"], clause + sfx, transcript_status=ts)
            )
        return out

    @staticmethod
    def _residue(hp: str, it: dict[str, str]) -> bool:
        # A changed start codon is written ``M1?``; an any-change rule on residue 1 takes it.
        if hp == "M1?" and it["spec"] == "M1" and it["alt_set"] == "*":
            return True
        if not re.fullmatch(r"[A-Z][0-9]+[A-Z]", hp) or hp[:-1] != it["spec"] or hp.endswith("X"):
            return False
        return it["alt_set"] == "*" or hp[-1] in it["alt_set"].split("|")

    def _splice_windows(self, r: SmallObservation) -> list[SmallMatch]:
        chrom = norm_chrom(r.chrom)
        rows = [w for w in self._splice.get(r.symbol, []) if norm_chrom(w["chr"]) == chrom]
        p1 = r.pos
        p2 = p1 + max(len(r.ref), 1) - 1
        inw = [
            w
            for w in rows
            if (s := _num(w["window_start"])) is not None
            and (e := _num(w["window_end"])) is not None
            and s <= p2
            and e >= p1
        ]
        is_indel = len(r.ref) != len(r.alt)
        first, last = indel_change(p1, r.ref, r.alt)
        out = []
        for item_id in dict.fromkeys(w["item_id"] for w in inw):
            w = [x for x in inw if x["item_id"] == item_id]
            table = "lof" if ".lof." in item_id else "small_variants"
            # A splice item takes any indel in its window; a loss-of-function item only one
            # that changes a canonical base.
            if is_indel and table == "lof":
                w = [x for x in w if _changes_canonical(x, first, last)]
                if not w:
                    continue
            sides = "/".join(dict.fromkeys(x["side"] for x in w))
            if is_indel:
                tier = "indel"
            else:
                canon = {_num(x[c]) for x in w for c in ("canonical_1", "canonical_2")}
                ext = {_num(v) for x in w for v in x["extended_positions"].split(";")}
                if p1 in canon:
                    tier = "canonical"
                elif p1 in ext:
                    tier = "extended"
                elif r.clinvar_pathogenic:
                    tier = "pathogenic"
                else:
                    continue
            if table == "lof":
                lf = self._lof.get(item_id, {})
                if tier == "pathogenic":
                    if lf.get("non_truncating_policy") != "clinvar_pathogenic":
                        continue
                else:
                    need = {
                        "canonical": "splice_canonical",
                        "extended": "splice_extended",
                        "indel": "splice_region_deletion",
                    }[tier]
                    if need not in lf.get("lof_consequences", "").split(";"):
                        continue
            clause = {
                "canonical": f"2e splice canonical position ({sides})",
                "extended": f"2e splice extended position ({sides})",
                "indel": (
                    f"2e indel changing a canonical splice position ({sides})"
                    if table == "lof"
                    else f"2e indel overlapping splice window ({sides})"
                ),
                "pathogenic": f"2e splice window substitution, clinvar pathogenic ({sides})",
            }[tier]
            out.append(self._emit(r, table, item_id, clause))
        return out

    def _exons_of(self, it: dict[str, str]) -> list[tuple[str, int, int]]:
        if it["item_id"] not in self._item_exons:
            lo, hi = _num(it["spec"].split("-")[0]), _num(it["spec"].split("-")[-1])
            wanted = set(range(lo, hi + 1)) if lo is not None and hi is not None else set()
            self._item_exons[it["item_id"]] = [
                (norm_chrom(e["chr"]), s, t)
                for e in self._exons
                if e["symbol"] == it["symbol"]
                and it["transcript"] in (e["transcript_id"], e["refseq_equivalent"])
                and _num(e["exon_number"]) in wanted
                and (s := _num(e["start"])) is not None
                and (t := _num(e["end"])) is not None
            ]
        return self._item_exons[it["item_id"]]

    def _exon_and_class(self, r: SmallObservation, cand: list[dict[str, str]]) -> list[SmallMatch]:
        out = []
        chrom = norm_chrom(r.chrom)
        for it in cand:
            if it["spec_type"] not in ("exon", "consequence_class"):
                continue
            if r.consequence not in consequence_filter_terms(it["consequence_filter"]):
                continue
            if it["spec_type"] == "exon":
                if not any(c == chrom and s <= r.pos <= t for c, s, t in self._exons_of(it)):
                    continue
                clause = f"2f {r.consequence} in exon {it['spec']}"
            else:
                clause = f"2g {r.consequence} in consequence class {it['consequence_filter']}"
            out.append(self._emit(r, "small_variants", it["item_id"], clause))
        return out

    def _truncation_rule(self, r: SmallObservation) -> str:
        chrom = norm_chrom(r.chrom)
        hits = [
            t["truncation_rule"]
            for t in self._trunc
            if t["symbol"] == r.symbol
            and norm_chrom(t["chr"]) == chrom
            and (s := _num(t["start"])) is not None
            and (e := _num(t["end"])) is not None
            and s <= r.pos <= e
        ]
        return ",".join(dict.fromkeys(hits))

    def _loss_of_function(self, r: SmallObservation) -> list[SmallMatch]:
        out = []
        for lf in self._lof_by.get(r.symbol, []):
            if r.consequence in lf["lof_consequences"].split(";"):
                tr = self._truncation_rule(r) if r.consequence in TRUNCATING else ""
                clause = f"6 consequence {r.consequence} in lof_consequences"
                out.append(self._emit(r, "lof", lf["item_id"], clause, truncation_rule=tr))
            elif lf["non_truncating_policy"] == "clinvar_pathogenic" and r.clinvar_pathogenic:
                clause = "6 non_truncating_policy clinvar_pathogenic"
                out.append(self._emit(r, "lof", lf["item_id"], clause))
        return out

    def _haplotype_matches(self, observations: Sequence[SmallObservation]) -> list[SmallMatch]:
        if not observations or not self._haplotypes:
            return []

        def key(chrom: str, pos: object, ref: str, alt: str) -> str:
            return f"{norm_chrom(chrom)} {pos} {ref.upper()} {alt.upper()}"

        calls = [(o, key(o.chrom, o.pos, o.ref, o.alt)) for o in observations]
        held_keys = {k for _, k in calls}
        by_item: dict[str, list[dict[str, str]]] = {}
        for h in self._haplotypes:
            by_item.setdefault(h["item_id"], []).append(h)
        out = []
        for item_id, rows in by_item.items():
            n = _num(rows[0]["n_components"])
            if n is None or len(rows) < n:
                continue
            need = [h for h in rows if h["genome_carries_alt"] != "yes"]
            held = [h for h in rows if h["genome_carries_alt"] == "yes"]
            need_keys = {key(h["chr"], _num(h["pos"]), h["ref"], h["alt"]) for h in need}
            reverted = {key(h["chr"], _num(h["pos"]), h["alt"], h["ref"]) for h in held}
            if not need or not need_keys <= held_keys or reverted & held_keys:
                continue
            ref_note = f", {len(held)} carried by the {self.build} reference" if held else ""
            clause = (
                f"2h haplotype: all {len(rows)} components among the sample's calls"
                f"{ref_note} (unphased)"
            )
            for o, k in calls:
                if k in need_keys:
                    out.append(self._emit(o, "small_variants", item_id, clause))
        return out

"""``snvs`` command: SNV/indel VCF -> Curator table.

Port of the legacy ``generateIGVnavInput.py``. Reads a VEP-annotated somatic or
germline VCF and emits the IGVNav/Curator table. The VCF backend is ``pysam``
(the legacy script used the abandoned PyVCF); the transformation, filters and
output columns are preserved.

Behavioural notes vs. the original script (intentional, flagged for review):

* The ``ALT`` column contains the alt allele(s) joined by ``,`` (e.g. ``T``)
  rather than PyVCF's Python list repr (e.g. ``[T]``).
* ``T_VAF`` / ``N_VAF`` from FORMAT ``AF``/``VAF`` are scalarised (first value)
  and rounded to 4 dp to remove pysam's float32 widening noise, instead of
  being written as a one-element list.
* Tumor/normal samples are never inferred from sample names (the legacy script
  relied on a ``-N-`` naming convention). Somatic VCFs require explicit
  ``--tumor-name``/``--normal-name`` values that must match VCF header samples.
  Germline VCFs use the given names when supplied, otherwise the legacy column
  order (first sample = normal, optional second sample = tumor).
* The CLI defaults ``--hotspot-snv``, ``--hotspot-indel`` and
  ``--curation-ann`` to the bundled reference set
  (``vcf2curator.resources.reference``). ``--cgc`` is optional and has no
  default. The ``SnvParser`` API skips (leaves blank) any resource it is not
  given.
* The IGVnav symlink side-effect and the unused ``--vardict`` input are dropped.
* The ``NUM_TOOLS`` column is dropped.
* ``ASSESSMENT`` is the last column, empty without ``--dictionary``.
* With ``--dictionary`` every record is matched to the release's small-variant and
  loss-of-function items (:mod:`vcf2curator.dictionary.small_match`); HOTSPOT,
  ASSESSMENT and CURATE come from the matches
  (:mod:`vcf2curator.dictionary.small_readings`), CGC_ANN is empty, and the hotspot
  tables, the curation table and the hardcoded non-coding loci are not read. A somatic
  record is kept when the legacy rule admits it or any item matched; on whole-genome
  germline data, the gene gate is a release gene instead of a Cancer Gene Census gene.
* Header definitions of FORMAT/INFO fields this command never reads are relaxed
  in memory to ``Number=.,Type=String`` before records are parsed. Merged
  multi-caller VCFs (e.g. Mutect2's ``SB`` header with SAGE's float ``SB``
  values) otherwise fail in htslib; PyVCF never checked them.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass, field
from pathlib import Path
from typing import Annotated, Any

import pysam
import typer

from vcf2curator.annotations.aminoacid import tri_to_single_aa
from vcf2curator.annotations.cgc import CgcLookup, load_cgc
from vcf2curator.annotations.curation import annotate_curate_tag, load_curation
from vcf2curator.annotations.hotspot import (
    annotate_hotspot,
    check_noncoding_hotspot,
    load_hotspot,
)
from vcf2curator.commands._shared import (
    DEFAULT_CANCER_TYPE,
    CancerTypeOpt,
    QuietOpt,
    VerboseOpt,
    fail,
)
from vcf2curator.curator.schema import VcfType, columns_for
from vcf2curator.curator.writer import CuratorWriter, Row
from vcf2curator.dictionary import Build, Release, read_release
from vcf2curator.dictionary.small_match import (
    SmallMatch,
    SmallObservation,
    SmallVariantMatcher,
    SymbolNormaliser,
    hgvsp_short,
    vep_consequence,
)
from vcf2curator.dictionary.small_readings import SmallReader, SmallReading
from vcf2curator.exceptions import InputValidationError, Vcf2CuratorError
from vcf2curator.logging_config import configure_logging, get_logger
from vcf2curator.resources.reference import (
    DEFAULT_CURATION,
    DEFAULT_HOTSPOT_INDEL,
    DEFAULT_HOTSPOT_SNV,
    default_label,
)

logger = get_logger()

# Default FILTER values kept, per VCF type (legacy behaviour).
_DEFAULT_SOMATIC_FILTERS = frozenset({"PASS", "LowQual"})
_DEFAULT_GERMLINE_FILTERS = frozenset({"PASS"})

# VCF fields this command reads (plus GT, which htslib encodes specially).
# Header definitions of every other FORMAT/INFO field are relaxed in memory so
# mistyped, unused fields cannot break parsing.
_USED_FORMAT = frozenset({"GT", "DP", "AD", "AF", "VAF", "DP4"})
_USED_INFO = frozenset({"CSQ"})


@dataclass(frozen=True)
class SnvFilterConfig:
    """Tunable filter thresholds, all defaulting to the legacy behaviour.

    Attributes:
        impacts: VEP IMPACT values considered actionable.
        keep_filters: FILTER values to keep; ``None`` selects the per-VCF-type
            default (somatic: PASS/LowQual, germline: PASS).
        include_splice: Keep splice-region variants regardless of IMPACT.
        include_hotspot: Keep hotspot variants regardless of IMPACT (somatic).
        wgs_min_alt: Minimum tumor ALT read support for WGS somatic calls.
        exclude_hla: Drop germline WGS variants in HLA genes.
        require_pathogenic_missense: Drop germline missense variants unless the
            clinical significance contains "pathogenic".
        require_pathogenic_splice: Drop germline splice variants unless the
            clinical significance contains "pathogenic".
    """

    impacts: frozenset[str] = frozenset({"HIGH", "MODERATE"})
    keep_filters: frozenset[str] | None = None
    include_splice: bool = True
    include_hotspot: bool = True
    wgs_min_alt: int = 5
    exclude_hla: bool = True
    require_pathogenic_missense: bool = True
    require_pathogenic_splice: bool = True

    def resolved_filters(self, vcftype: VcfType) -> frozenset[str]:
        """Return the FILTER allow-list, falling back to the per-type default."""
        if self.keep_filters is not None:
            return self.keep_filters
        return _DEFAULT_SOMATIC_FILTERS if vcftype is VcfType.SOMATIC else _DEFAULT_GERMLINE_FILTERS


@dataclass
class SnvParser:
    """Parse a VEP-annotated SNV/indel VCF into Curator rows.

    Attributes:
        vcftype: Somatic or germline call set.
        cgc_path: Optional Cancer Gene Census TSV.
        hotspot_snv_path: Optional cancer hotspot SNV CSV.
        hotspot_indel_path: Optional cancer hotspot indel CSV.
        curation_path: Optional curation annotation CSV.
        wgs: Apply whole-genome-sequencing filters instead of panel filters.
        filters: Tunable filter thresholds.
        tumor_name: Tumor sample name as in the VCF header. Required for
            somatic VCFs; optional for germline.
        normal_name: Normal sample name as in the VCF header. Required for
            somatic VCFs; optional for germline.
        dictionary: Dictionary release; when given, HOTSPOT, ASSESSMENT and CURATE
            come from its items and the other resources are not read.
        build: Genome build of the VCF, for ``dictionary``.
        cancer_type: Cancer type matched against the curation table's ``prefix`` column.
    """

    vcftype: VcfType
    cgc_path: str | Path | None = None
    hotspot_snv_path: str | Path | None = None
    hotspot_indel_path: str | Path | None = None
    curation_path: str | Path | None = None
    wgs: bool = False
    filters: SnvFilterConfig = field(default_factory=SnvFilterConfig)
    tumor_name: str | None = None
    normal_name: str | None = None
    dictionary: Release | None = None
    build: Build = Build.HG19
    cancer_type: str = DEFAULT_CANCER_TYPE

    def columns(self) -> tuple[str, ...]:
        """Return the Curator columns for this VCF type."""
        return columns_for(self.vcftype)

    # -- resource loading ---------------------------------------------------

    def _load_resources(self) -> _Resources:
        if self.dictionary is not None:
            return _Resources({}, None, None, None)
        cgc: CgcLookup = load_cgc(self.cgc_path) if self.cgc_path else {}
        hotspot_snv = load_hotspot(self.hotspot_snv_path, "snv") if self.hotspot_snv_path else None
        hotspot_indel = (
            load_hotspot(self.hotspot_indel_path, "indel") if self.hotspot_indel_path else None
        )
        curation = load_curation(self.curation_path) if self.curation_path else None
        return _Resources(cgc, hotspot_snv, hotspot_indel, curation)

    # -- public API ---------------------------------------------------------

    def _open(self, input_path: str | Path) -> pysam.VariantFile:
        try:
            vcf = pysam.VariantFile(str(input_path))
        except (OSError, ValueError) as exc:
            raise InputValidationError(f"Could not open VCF {input_path}: {exc}") from exc
        relaxed = _relax_unused_header_fields(vcf.header)
        if relaxed:
            logger.debug(
                "Relaxed %d unused header definitions to Number=.,Type=String: %s",
                len(relaxed),
                ", ".join(relaxed),
            )
        return vcf

    def _csq_keys(self, vcf: pysam.VariantFile) -> list[str]:
        if "CSQ" not in vcf.header.info:
            raise InputValidationError(
                "Input VCF has no CSQ INFO field; a VEP-annotated VCF is required."
            )
        description = vcf.header.info["CSQ"].description
        if not description:
            raise InputValidationError("CSQ INFO header has no field description.")
        if "Format: " in description:
            fields = description.split("Format: ")[-1]
        else:
            fields = description.split(": ")[1]
        return fields.split("|")

    def _resolve_samples(self, vcf: pysam.VariantFile) -> _Samples:
        """Resolve the normal/tumor sample names against the VCF header.

        Names are taken as given and never inferred from naming conventions.
        """
        header = [str(name) for name in vcf.header.samples]
        given = [n for n in (self.normal_name, self.tumor_name) if n is not None]
        missing = [n for n in given if n not in header]
        if missing:
            raise InputValidationError(
                f"Sample(s) {missing} not found in VCF header samples {header}"
            )
        if self.tumor_name is not None and self.tumor_name == self.normal_name:
            raise InputValidationError(
                f"Tumor and normal sample names must differ (both {self.tumor_name!r})"
            )

        if self.vcftype is VcfType.SOMATIC:
            if self.tumor_name is None or self.normal_name is None:
                raise InputValidationError(
                    "Somatic VCFs require both --tumor-name and --normal-name "
                    f"(VCF header samples: {header})"
                )
            return _Samples(normal=self.normal_name, tumor=self.tumor_name)

        if given:
            if self.normal_name is None:
                raise InputValidationError("--tumor-name given without --normal-name")
            return _Samples(normal=self.normal_name, tumor=self.tumor_name)
        # Germline without names: legacy column order, never name-based.
        if not header:
            raise InputValidationError("Germline VCF has no samples")
        return _Samples(normal=header[0], tumor=header[1] if len(header) > 1 else None)

    def validate(self, input_path: str | Path) -> None:
        """Check the VCF is readable, VEP-annotated, and has required CSQ keys."""
        vcf = self._open(input_path)
        try:
            csq_keys = self._csq_keys(vcf)
            required = {
                "SYMBOL",
                "Gene",
                "IMPACT",
                "Consequence",
                "Feature",
                "HGVSc",
                "HGVSp",
                "CLIN_SIG",
                "BrcaEx_ClinicalSignificance",
            }
            missing = required - set(csq_keys)
            if missing:
                raise InputValidationError(
                    f"CSQ annotation is missing required fields: {sorted(missing)}"
                )
        finally:
            vcf.close()

    def parse(self, input_path: str | Path) -> Iterator[Row]:
        """Yield Curator rows parsed from a VEP-annotated VCF."""
        resources = self._load_resources()
        readings = self._dictionary_readings(input_path) if self.dictionary is not None else None
        vcf = self._open(input_path)
        keep_filters = self.filters.resolved_filters(self.vcftype)

        try:
            csq_keys = self._csq_keys(vcf)
            samples = self._resolve_samples(vcf)
            for record in _records(vcf, input_path):
                if "CSQ" not in record.info:
                    continue
                row = self._process_record(
                    record, csq_keys, resources, keep_filters, samples, readings
                )
                if row is not None:
                    yield row
        finally:
            vcf.close()

    def _dictionary_readings(self, input_path: str | Path) -> _Readings:
        """Match every record of the VCF (one sample's calls) and read the matches."""
        assert self.dictionary is not None
        normalise = SymbolNormaliser(self.dictionary)
        matcher = SmallVariantMatcher(self.dictionary, self.build)
        observations: list[SmallObservation] = []
        vcf = self._open(input_path)
        try:
            csq_keys = self._csq_keys(vcf)
            for record in _records(vcf, input_path):
                if "CSQ" in record.info:
                    can = _canonical_csq(record.info["CSQ"], csq_keys)
                    observations.append(_observation(record, can, normalise))
        finally:
            vcf.close()
        by_obs: dict[str, list[SmallMatch]] = {}
        for m in matcher.match(observations):
            by_obs.setdefault(m.obs_id, []).append(m)
        reader = SmallReader(self.dictionary)
        genes = frozenset(self.dictionary.table("genes")["symbol"])
        return _Readings(
            {obs: reader.read(ms) for obs, ms in by_obs.items()},
            genes,
            normalise,
        )

    # -- per-record processing ---------------------------------------------

    def _process_record(
        self,
        record: pysam.VariantRecord,
        csq_keys: list[str],
        resources: _Resources,
        keep_filters: frozenset[str],
        samples: _Samples,
        readings: _Readings | None = None,
    ) -> Row | None:
        can = _canonical_csq(record.info["CSQ"], csq_keys)
        try:
            gene = can["SYMBOL"]
            ensembl_id = can["Gene"]
            clinsig = can["CLIN_SIG"]
            impact = can["IMPACT"]
            brca_ex = can["BrcaEx_ClinicalSignificance"]
            hgvsp = can["HGVSp"]
            consequence = can["Consequence"]
        except KeyError as exc:
            raise InputValidationError(f"CSQ annotation missing expected field {exc}") from exc

        gnomad = _gnomad_af(can, self.wgs)
        is_splice = "splice_region_variant" in consequence
        filter_col = _filter_col(record)
        alts = record.alts or ()
        ref = record.ref or ""
        is_snp = len(ref) == 1 and bool(alts) and all(len(a) == 1 for a in alts)

        cgc_ann = resources.cgc.get(ensembl_id, ("", ""))[0] if resources.cgc else ""
        assessment = ""
        matched = False
        in_release_gene = False
        if readings is not None:
            reading = readings.by_obs.get(_obs_id(record), _NO_READING)
            hotspot, assessment, curate = reading.hotspot, reading.assessment, reading.curate
            matched = reading is not _NO_READING
            in_release_gene = readings.normalise(gene) in readings.genes
        else:
            hotspot = self._annotate_hotspot(record, gene, hgvsp, consequence, is_snp, resources)
            curate = ""
            if resources.curation is not None:
                curate = annotate_curate_tag(
                    resources.curation, self.cancer_type, gene, self.vcftype.value
                )
        aa_change = tri_to_single_aa(hgvsp.split("p.")[1]) if hgvsp else ""

        shared = _SharedFields(
            chrom=record.chrom,
            start=record.pos - 1,
            end=record.pos,
            ref=ref,
            alt=",".join(alts),
            gene=gene,
            ensembl_id=ensembl_id,
            impact=impact,
            consequence=consequence,
            transcript=can["Feature"],
            hgvsc=can["HGVSc"],
            hgvsp=hgvsp,
            amino_acid=aa_change,
            hotspot=hotspot,
            clinsig=clinsig,
            gnomad=gnomad,
            brca_ex=brca_ex,
            cgc_ann=cgc_ann,
            curate=curate,
            assessment=assessment,
        )

        if self.vcftype is VcfType.SOMATIC:
            return self._somatic_row(
                record,
                samples,
                shared,
                impact,
                is_splice,
                hotspot,
                filter_col,
                keep_filters,
                can,
                alts,
                matched,
            )
        return self._germline_row(
            record,
            samples,
            shared,
            impact,
            is_splice,
            consequence,
            clinsig,
            filter_col,
            keep_filters,
            gene,
            cgc_ann,
            alts,
            in_release_gene if readings is not None else None,
        )

    def _annotate_hotspot(
        self,
        record: pysam.VariantRecord,
        gene: str,
        hgvsp: str,
        consequence: str,
        is_snp: bool,
        resources: _Resources,
    ) -> str:
        hotspot = "Hotspot" if check_noncoding_hotspot(record.chrom, record.pos) else ""
        have_hotspot_tables = (
            resources.hotspot_snv is not None and resources.hotspot_indel is not None
        )
        if hgvsp and have_hotspot_tables:
            if is_snp:
                gpos = f"{record.chrom}:{record.pos}"
                hotspot = annotate_hotspot(
                    gene, hgvsp, "snv", consequence, resources.hotspot_snv, gpos
                )
            else:
                hotspot = annotate_hotspot(
                    gene, hgvsp, "indel", consequence, resources.hotspot_indel
                )
        return hotspot

    def _somatic_row(
        self,
        record: pysam.VariantRecord,
        samples: _Samples,
        shared: _SharedFields,
        impact: str,
        is_splice: bool,
        hotspot: str,
        filter_col: str,
        keep_filters: frozenset[str],
        can: dict[str, str],
        alts: tuple[str, ...],
        matched: bool = False,
    ) -> Row | None:
        assert samples.tumor is not None  # guaranteed by _resolve_samples for somatic
        normal = record.samples[samples.normal]
        tumor = record.samples[samples.tumor]
        normal_dp, normal_alt, normal_vaf = _depth_alt_vaf(normal)
        tumor_dp, tumor_alt, tumor_vaf = _depth_alt_vaf(tumor)
        rsid = rs_ids(can.get("Existing_variation", ""), "&")

        actionable = (
            impact in self.filters.impacts
            or (self.filters.include_splice and is_splice)
            or (self.filters.include_hotspot and hotspot == "Hotspot")
        )
        if not self.wgs:
            keep = filter_col in keep_filters and actionable
        else:
            keep = (
                tumor_alt is not None
                and tumor_alt >= self.filters.wgs_min_alt
                and (impact in self.filters.impacts)
            )
        if not (keep or matched):
            return None

        return {
            **shared.base(),
            "T_DP": tumor_dp,
            "T_ALT": tumor_alt,
            "T_VAF": tumor_vaf,
            "N_DP": normal_dp,
            "N_ALT": normal_alt,
            "N_VAF": normal_vaf,
            "RSID": rsid,
        }

    def _germline_row(
        self,
        record: pysam.VariantRecord,
        samples: _Samples,
        shared: _SharedFields,
        impact: str,
        is_splice: bool,
        consequence: str,
        clinsig: str,
        filter_col: str,
        keep_filters: frozenset[str],
        gene: str,
        cgc_ann: str,
        alts: tuple[str, ...],
        in_release_gene: bool | None = None,
    ) -> Row | None:
        normal = record.samples[samples.normal]

        tumor_vaf: float = 0.0
        if samples.tumor is not None and len(alts) == 1:
            tumor = record.samples[samples.tumor]
            t_ad = _get(tumor, "AD")
            t_dp = _get(tumor, "DP")
            if t_ad and t_dp:
                tumor_vaf = float(t_ad[1]) / float(t_dp)

        actionable = impact in self.filters.impacts or (self.filters.include_splice and is_splice)
        panel_ok = len(alts) == 1 and filter_col in keep_filters and actionable and not self.wgs
        wgs_ok = self.wgs and (
            (
                len(alts) == 1
                and impact == "HIGH"
                and not (self.filters.exclude_hla and gene.startswith("HLA"))
            )
            or ("pathogenic" in clinsig)
        )

        if panel_ok:
            if (
                "missense_variant" in consequence
                and self.filters.require_pathogenic_missense
                and "pathogenic" not in clinsig
            ):
                return None
            if is_splice and self.filters.require_pathogenic_splice and "pathogenic" not in clinsig:
                return None
        elif wgs_ok:
            gene_ok = cgc_ann != "" if in_release_gene is None else in_release_gene
            if not gene_ok:
                return None
        else:
            return None

        n_dp = _get(normal, "DP")
        n_ad = _get(normal, "AD")
        if not (n_dp and n_ad):
            return None
        normal_alt = n_ad[1]
        normal_vaf = round(float(normal_alt) / float(n_dp), 2)

        return {
            **shared.base(),
            "N_DP": n_dp,
            "N_ALT": normal_alt,
            "N_VAF": normal_vaf,
            "T_VAF": round(tumor_vaf, 2),
            "RSID": rs_ids(record.id, ";"),
        }


# --------------------------------------------------------------------------
# Internal helpers and value objects
# --------------------------------------------------------------------------


_NO_READING = SmallReading("", "", "")


@dataclass(frozen=True)
class _Readings:
    """Dictionary readings of one VCF: per call, the release genes and the normaliser."""

    by_obs: dict[str, SmallReading]
    genes: frozenset[str]
    normalise: SymbolNormaliser


def _obs_id(record: pysam.VariantRecord) -> str:
    alt = (record.alts or ("",))[0]
    return f"{record.chrom}-{record.pos}-{record.ref}-{alt}"


def _csq_text(can: dict[str, str], key: str) -> str:
    value = can.get(key, "")
    return "" if value == "." else value


def _observation(
    record: pysam.VariantRecord, can: dict[str, str], normalise: SymbolNormaliser
) -> SmallObservation:
    """The matcher's view of a record: its first alternate allele and picked CSQ entry."""
    hgvsc = _csq_text(can, "HGVSc")
    clinsig = _csq_text(can, "CLIN_SIG")
    return SmallObservation(
        obs_id=_obs_id(record),
        chrom=record.chrom,
        pos=record.pos,
        ref=record.ref or "",
        alt=(record.alts or ("",))[0],
        symbol=normalise(_csq_text(can, "SYMBOL")),
        transcript=hgvsc.split(":")[0] if ":" in hgvsc else _csq_text(can, "Feature"),
        hgvs_p=hgvsp_short(_csq_text(can, "HGVSp")),
        consequence=vep_consequence(_csq_text(can, "Consequence")),
        clinvar_pathogenic="pathogenic" in clinsig and "conflicting" not in clinsig,
    )


@dataclass(frozen=True)
class _Resources:
    """Bundle of loaded annotation resources for one parse run."""

    cgc: CgcLookup
    hotspot_snv: Any
    hotspot_indel: Any
    curation: Any


@dataclass(frozen=True)
class _Samples:
    """Resolved VCF sample names for one parse run (``tumor`` may be absent)."""

    normal: str
    tumor: str | None


@dataclass(frozen=True)
class _SharedFields:
    """Columns common to somatic and germline rows."""

    chrom: str
    start: int
    end: int
    ref: str
    alt: str
    gene: str
    ensembl_id: str
    impact: str
    consequence: str
    transcript: str
    hgvsc: str
    hgvsp: str
    amino_acid: str
    hotspot: str
    clinsig: str
    gnomad: str
    brca_ex: str
    cgc_ann: str
    curate: str
    assessment: str = ""

    def base(self) -> dict[str, Any]:
        """Return the shared columns (CALL/TAG/NOTES intentionally blank)."""
        return {
            "CHROM": self.chrom,
            "START": self.start,
            "END": self.end,
            "REF": self.ref,
            "ALT": self.alt,
            "CALL": "",
            "TAG": "",
            "NOTES": "",
            "GENE": self.gene,
            "ENSEMBLID": self.ensembl_id,
            "IMPACT": self.impact,
            "CONSEQUENCE": self.consequence,
            "TRANSCRIPT": self.transcript,
            "HGVSc": self.hgvsc,
            "HGVSp": self.hgvsp,
            "AMINO_ACID": self.amino_acid,
            "HOTSPOT": self.hotspot,
            "CLIN_SIG": self.clinsig,
            "gnomAD": self.gnomad,
            "BRCAEx": self.brca_ex,
            "CGC_ANN": self.cgc_ann,
            "CURATE": self.curate,
            "ASSESSMENT": self.assessment,
        }


def rs_ids(value: str | None, sep: str) -> str:
    """Keep only dbSNP ``rs`` identifiers from a ``sep``-joined identifier list.

    Args:
        value: Identifier list, e.g. VEP ``Existing_variation`` or the VCF ID column.
        sep: Separator between identifiers in ``value``.

    Returns:
        The ``rs`` identifiers joined by ``sep``; empty when there are none.
    """
    if not value:
        return ""
    return sep.join(i for i in value.split(sep) if i.startswith("rs"))


def _canonical_csq(csq_value: Any, csq_keys: list[str]) -> dict[str, str]:
    """Return the canonical transcript CSQ, or the first if none is canonical."""
    transcripts = (csq_value,) if isinstance(csq_value, str) else tuple(csq_value)
    parsed = [{csq_keys[idx]: ann for idx, ann in enumerate(t.split("|"))} for t in transcripts]
    for entry in parsed:
        if entry.get("CANONICAL") == "YES":
            return entry
    return parsed[0]


def _gnomad_af(can: dict[str, str], wgs: bool) -> str:
    """Select the gnomAD AF field matching the legacy precedence."""
    if "gnomAD_AF" in can:
        return can["gnomAD_AF"]
    return can["gnomADg_AF"] if wgs else can["gnomADe_AF"]


def _filter_col(record: pysam.VariantRecord) -> str:
    """Collapse the FILTER field to a single legacy-style value."""
    filters = [str(key) for key in record.filter.keys()]
    if not filters or filters == ["PASS"]:
        return "PASS"
    return filters[0]


def _get(sample: pysam.VariantRecordSample, key: str) -> Any:
    """Return a FORMAT value for a sample, or None if absent."""
    try:
        return sample[key]
    except KeyError:
        return None


def _has(sample: pysam.VariantRecordSample, key: str) -> bool:
    return key in sample.keys()


def _scalar(value: Any) -> Any:
    """Reduce a one-element tuple/list (e.g. Number=A field) to a scalar.

    Float values are rounded to 4 dp to strip the float32 -> float64 widening
    noise pysam introduces (e.g. 0.33 read back as 0.33000001311302185).
    """
    if isinstance(value, (tuple, list)):
        value = value[0] if value else None
    if isinstance(value, float):
        return round(value, 4)
    return value


def _depth_alt_vaf(sample: pysam.VariantRecordSample) -> tuple[Any, Any, Any]:
    """Extract (DP, ALT depth, VAF) with the legacy DP4 fallback."""
    if _has(sample, "DP"):
        dp = sample["DP"]
    else:
        dp = sum(sample["DP4"])
    if _has(sample, "AD"):
        alt = sample["AD"][1]
    else:
        alt = sum(sample["DP4"][2:])
    if _has(sample, "AF"):
        vaf = _scalar(sample["AF"])
    else:
        vaf = _scalar(_get(sample, "VAF"))
    return dp, alt, vaf


def _relax_unused_header_fields(header: pysam.VariantHeader) -> list[str]:
    """Redefine unused FORMAT/INFO fields as ``Number=.,Type=String``, in memory.

    Merged multi-caller VCFs can declare a field one way and store another
    (Mutect2 declares ``SB`` as 4 integers, SAGE writes one float), which htslib
    rejects. Fields this command reads (``_USED_FORMAT``/``_USED_INFO``), Flags,
    and fields already ``Number=.,Type=String`` are left untouched. The file on
    disk is not modified.

    Returns:
        The relaxed fields as ``FORMAT/<ID>`` / ``INFO/<ID>`` labels.
    """
    relaxed: list[str] = []
    for tag, section, used in (
        ("FORMAT", header.formats, _USED_FORMAT),
        ("INFO", header.info, _USED_INFO),
    ):
        for key in list(section):
            meta = section[key]
            if key in used or meta.type == "Flag":
                continue
            if meta.number == "." and meta.type == "String":
                continue
            meta.remove_header()
            header.add_line(
                f"##{tag}=<ID={key},Number=.,Type=String,"
                f'Description="Relaxed by vcf2curator (unused by snvs)">'
            )
            relaxed.append(f"{tag}/{key}")
    return relaxed


def _records(vcf: pysam.VariantFile, input_path: str | Path) -> Iterator[pysam.VariantRecord]:
    """Iterate VCF records, turning htslib parse failures into clean errors."""
    records = iter(vcf)
    last: str | None = None
    while True:
        try:
            record = next(records)
        except StopIteration:
            return
        except (OSError, ValueError) as exc:
            after = f" after record {last}" if last else " at the first record"
            raise InputValidationError(
                f"Could not parse VCF {input_path}{after}: {exc}. A field this "
                "command reads may not match its header definition."
            ) from exc
        last = f"{record.chrom}:{record.pos}"
        yield record


# -- CLI command -----------------------------------------------------------


def snvs(
    input_file: Annotated[
        Path,
        typer.Option(
            "--input",
            "-i",
            exists=True,
            dir_okay=False,
            help="VEP-annotated VCF (optionally bgzipped).",
        ),
    ],
    output: Annotated[Path, typer.Option("--output", "-o", help="Destination Curator TSV.")],
    vcftype: Annotated[VcfType, typer.Option("--vcftype", help="Call set type.")],
    cgc: Annotated[
        Path | None,
        typer.Option(
            "--cgc",
            exists=True,
            dir_okay=False,
            help="Cancer Gene Census TSV (not bundled; CGC_ANN is blank without it).",
        ),
    ] = None,
    hotspot_snv: Annotated[
        Path,
        typer.Option(
            "--hotspot-snv",
            exists=True,
            dir_okay=False,
            help="Cancer hotspot SNV CSV.",
            show_default=default_label("hotspot_snv"),
        ),
    ] = DEFAULT_HOTSPOT_SNV,
    hotspot_indel: Annotated[
        Path,
        typer.Option(
            "--hotspot-indel",
            exists=True,
            dir_okay=False,
            help="Cancer hotspot indel CSV.",
            show_default=default_label("hotspot_indel"),
        ),
    ] = DEFAULT_HOTSPOT_INDEL,
    curation: Annotated[
        Path,
        typer.Option(
            "--curation-ann",
            exists=True,
            dir_okay=False,
            help="Curation annotation CSV.",
            show_default=default_label("curation"),
        ),
    ] = DEFAULT_CURATION,
    cancer_type: CancerTypeOpt = DEFAULT_CANCER_TYPE,
    tumor_name: Annotated[
        str | None,
        typer.Option(
            "--tumor-name",
            help="Tumor sample name as in the VCF header (required for somatic).",
        ),
    ] = None,
    normal_name: Annotated[
        str | None,
        typer.Option(
            "--normal-name",
            help="Normal sample name as in the VCF header (required for somatic).",
        ),
    ] = None,
    wgs: Annotated[bool, typer.Option("--wgs", help="Apply WGS filters.")] = False,
    impact: Annotated[
        list[str] | None,
        typer.Option(
            "--impact", help="Actionable IMPACT values (repeatable; default HIGH, MODERATE)."
        ),
    ] = None,
    keep_filter: Annotated[
        list[str] | None,
        typer.Option(
            "--keep-filter",
            help="FILTER values to keep (repeatable; default PASS/LowQual somatic, PASS germline).",
        ),
    ] = None,
    wgs_min_alt: Annotated[
        int, typer.Option("--wgs-min-alt", help="Min tumor ALT reads (WGS).")
    ] = 5,
    include_splice: Annotated[
        bool,
        typer.Option("--include-splice/--no-include-splice", help="Keep splice-region variants."),
    ] = True,
    include_hotspot: Annotated[
        bool, typer.Option("--include-hotspot/--no-include-hotspot", help="Keep hotspot variants.")
    ] = True,
    dictionary: Annotated[
        Path | None,
        typer.Option(
            "--dictionary",
            exists=True,
            file_okay=False,
            help="Dictionary release: HOTSPOT, ASSESSMENT and CURATE from its items.",
        ),
    ] = None,
    build: Annotated[
        Build, typer.Option("--build", help="Genome build of the VCF, for --dictionary.")
    ] = Build.HG19,
    dry_run: Annotated[
        bool, typer.Option("--dry-run", help="Parse and report counts without writing output.")
    ] = False,
    verbose: VerboseOpt = False,
    quiet: QuietOpt = False,
) -> None:
    """Convert a VEP-annotated SNV/indel VCF into a Curator table."""
    logger = configure_logging(verbose=verbose, quiet=quiet)
    if wgs and cgc is None and dictionary is None and vcftype == VcfType.GERMLINE:
        logger.warning("--wgs without --cgc: germline WGS keeps only CGC genes, so no rows pass.")

    filters = SnvFilterConfig(
        impacts=frozenset(impact) if impact else SnvFilterConfig().impacts,
        keep_filters=frozenset(keep_filter) if keep_filter else None,
        include_splice=include_splice,
        include_hotspot=include_hotspot,
        wgs_min_alt=wgs_min_alt,
    )
    parser = SnvParser(
        vcftype=vcftype,
        cgc_path=cgc,
        hotspot_snv_path=hotspot_snv,
        hotspot_indel_path=hotspot_indel,
        curation_path=curation,
        wgs=wgs,
        filters=filters,
        tumor_name=tumor_name,
        normal_name=normal_name,
        build=build,
        cancer_type=cancer_type,
    )

    try:
        if dictionary is not None:
            parser.dictionary = read_release(dictionary)
            logger.info("Dictionary release %s, build %s", parser.dictionary.version, build.value)
        if dry_run:
            count = sum(1 for _ in parser.parse(input_file))
            logger.info("Dry run: %d rows would be written to %s", count, output)
            typer.echo(f"[dry-run] {count} rows")
            return
        writer = CuratorWriter(parser.columns())
        count = writer.write(parser.parse(input_file), output)
        typer.echo(f"Wrote {count} rows to {output}")
    except Vcf2CuratorError as exc:
        fail(exc)

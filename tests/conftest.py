"""Shared pytest fixtures."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

pytest_plugins = ["small_release"]

FIXTURES = Path(__file__).parent / "fixtures"


@pytest.fixture
def fixtures_dir() -> Path:
    """Return the directory holding sample input files."""
    return FIXTURES


# Read-pair start positions per SV event; "dup" reads all start together so the
# event fails SAME_START_READS.
_EVENT_READ_STARTS = {
    "del": (900, 950, 1010, 1050),
    "dup": (2950, 2950, 2950, 2950),
    "inv": (4900, 4950, 5010, 5050),
    "ins": (6900, 6950, 7010, 7050),
    "tra": (7900, 7950, 8010, 8050),
}


def _read(header: pysam.AlignmentHeader, name: str, start: int, flag: int) -> pysam.AlignedSegment:
    read = pysam.AlignedSegment(header)
    read.query_name = name
    read.flag = flag
    read.reference_id = 0
    read.reference_start = start
    read.mapping_quality = 60
    read.cigarstring = "50M"
    read.query_sequence = "A" * 50
    read.query_qualities = pysam.qualitystring_to_array("I" * 50)
    return read


@pytest.fixture
def sv_bam(tmp_path: Path) -> Path:
    """Build a small sorted, indexed BAM holding the GRIDSS fixture's supporting reads."""
    header = pysam.AlignmentHeader.from_dict(
        {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "1", "LN": 20000}]}
    )
    reads = []
    for event, starts in _EVENT_READ_STARTS.items():
        for i, start in enumerate(starts, start=1):
            name = f"{event}_r{i}"
            reads.append(_read(header, name, start, flag=0x1 | 0x40))
            reads.append(_read(header, name, start + 300, flag=0x1 | 0x80))
    # A supplementary alignment and an unrelated read, both of which must be ignored.
    reads.append(_read(header, "del_r1", 15000, flag=0x1 | 0x40 | 0x800))
    reads.append(_read(header, "unrelated", 500, flag=0))

    unsorted = tmp_path / "unsorted.bam"
    with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
        for read in reads:
            out.write(read)
    bam = tmp_path / "tumor.bam"
    pysam.sort("-o", str(bam), str(unsorted))
    pysam.index(str(bam))
    return bam


# -- made-up Dictionary release and partner gene tables -----------------------
#
# Invented genes: GENEA and GENEB overlap on chromosome 1 (release genes); GENEC
# and GENED are partner genes only. GENED's hg19 transcript has fewer exons than
# its hg38 one, so its hg19 numbers are model numbers.

_LOCI = (
    "symbol\thgnc_id\tchr\tstart\tend\tstrand\n"
    "GENEA\tHGNC:1\t1\t1000\t5000\t+\n"
    "GENEB\tHGNC:2\t1\t4500\t6000\t-\n"
)
_EXON_HEAD = (
    "transcript_role\tsymbol\tchr\tstrand\tstart\tend\texon_number\tmodel_exon_number"
    "\tcds_start_pos\tcds_end_pos\tcoding\n"
)
_EXONS_HG19 = (
    _EXON_HEAD + "grch37_model\tGENEA\t1\t+\t1000\t1100\t1\t1\t1\t101\tyes\n"
    "grch37_model\tGENEA\t1\t+\t2000\t2100\t2\t2\t102\t202\tyes\n"
    "other\tGENEA\t1\t+\t3000\t3100\t3\t3\t\t\tno\n"
    "grch37_model\tGENEA\t1\t+\t4000\t4100\t\t4\t203\t303\tyes\n"
    "grch37_model\tGENEB\t1\t-\t5500\t5600\t1\t1\t1\t101\tyes\n"
)
_INTRON_HEAD = (
    "transcript_role\tsymbol\tchr\tstart\tend\tintron_number\tmodel_intron_number\tphase\n"
)
_INTRONS_HG19 = (
    _INTRON_HEAD + "grch37_model\tGENEA\t1\t1101\t1999\t1\t1\t1\n"
    "grch37_model\tGENEA\t1\t2101\t3999\t2\t2\t2\n"
)
_EXONS_HG38 = (
    "transcript_role\tsymbol\tchr\tstrand\tstart\tend\texon_number\tcds_start_pos\tcds_end_pos\tcoding\n"
    "mane_select\tGENEA\t1\t+\t1000\t1100\t1\t1\t101\tyes\n"
)
_INTRONS_HG38 = (
    "transcript_role\tsymbol\tchr\tstart\tend\tintron_number\tphase\n"
    "mane_select\tGENEA\t1\t1101\t1999\t1\t1\n"
)
_FUSIONS = (
    "item_id\tdriver_symbol\tdriver_position\tpartner_symbol\tdriver_introns\tpartner_introns"
    "\tframe_requirement\n"
    "GENEA-ANY.001\tGENEA\t3prime\t*\t1-2\t\tin_frame\n"
)
_SVS = (
    "item_id\tsymbol\tsv_class\tregion\tpartner_locus\n"
    "GENEB.del.001\tGENEB\tintragenic_deletion\tex1\t\n"
    "GENEB.flank.001\tGENEB\tenhancer_hijack\t\t*\n"
)
_INTERVAL_HEAD = (
    "item_id\tsymbol\tsv_class\tregion\trefseq_equivalent\tchr\tbreakend_a_start\tbreakend_a_end"
    "\tbreakend_b_start\tbreakend_b_end\tbreakend_rule\n"
)
_INTERVALS_HG19 = (
    _INTERVAL_HEAD
    + "GENEB.del.001\tGENEB\tintragenic_deletion\tex1\tNM_B\t1\t4600\t5400\t5700\t5900"
    "\ttwo_breakends_in_intervals\n"
)
_WINDOW_HEAD = "item_id\tsymbol\tsv_class\tchr\twindow_start\twindow_end\n"
_WINDOWS_HG19 = _WINDOW_HEAD + "GENEB.flank.001\tGENEB\tenhancer_hijack\t1\t6100\t7000\n"
_LOF = (
    "item_id\tsymbol\tlof_consequences\n"
    "GENEA.lof.001\tGENEA\tintragenic_breakpoint;intragenic_inversion\n"
)
MADE_UP_RELEASE = {
    "dictionary_genes.tsv": "symbol\thgnc_id\nGENEA\tHGNC:1\nGENEB\tHGNC:2\n",
    "dictionary_gene_loci_hg19.tsv": _LOCI,
    "dictionary_gene_loci_hg38.tsv": _LOCI,
    "dictionary_exons_hg19.tsv": _EXONS_HG19,
    "dictionary_introns_hg19.tsv": _INTRONS_HG19,
    "dictionary_exons_hg38.tsv": _EXONS_HG38,
    "dictionary_introns_hg38.tsv": _INTRONS_HG38,
    "dictionary_fusions.tsv": _FUSIONS,
    "dictionary_structural_variants.tsv": _SVS,
    "dictionary_sv_intervals_hg19.tsv": _INTERVALS_HG19,
    "dictionary_sv_intervals_hg38.tsv": _INTERVAL_HEAD,
    "dictionary_sv_windows_hg19.tsv": _WINDOWS_HG19,
    "dictionary_sv_windows_hg38.tsv": _WINDOW_HEAD,
    "dictionary_lof_items.tsv": _LOF,
}
_PARTNER_GENES = (
    "symbol\thgnc_id\tchr\tstart\tend\tstrand\ttranscript\n"
    "GENEA\tHGNC:1\t1\t1000\t5000\t+\tTXA\n"
    "GENEC\tHGNC:3\t2\t10000\t20000\t+\tTXC\n"
    "GENED\tHGNC:4\t3\t30000\t40000\t+\tTXD\n"
)
_PARTNER_EXON_HEAD = "symbol\texon\tstart\tend\tcds_start\tcds_end\n"
_PARTNER_EXONS_SHARED = (
    "GENEA\t1\t1000\t1100\t1\t101\n"
    "GENEC\t1\t10000\t10100\t1\t101\n"
    "GENEC\t2\t12000\t12100\t102\t202\n"
    "GENEC\t3\t15000\t15100\t203\t303\n"
    "GENED\t1\t30000\t30100\t1\t101\n"
    "GENED\t2\t32000\t32100\t102\t202\n"
)
MADE_UP_PARTNERS = {
    "genes_hg19": _PARTNER_GENES,
    "genes_hg38": _PARTNER_GENES,
    "exons_hg19": _PARTNER_EXON_HEAD + _PARTNER_EXONS_SHARED,
    "exons_hg38": _PARTNER_EXON_HEAD + _PARTNER_EXONS_SHARED + "GENED\t3\t35000\t35100\t203\t303\n",
}


def _sha256(path: Path) -> str:
    import hashlib

    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_release(d: Path, tables: dict[str, str]) -> Path:
    """Write release tables and their manifest into ``d``."""
    d.mkdir()
    lines = ["file\tsha256\trows\tthin_version"]
    for name, text in tables.items():
        (d / name).write_text(text)
        lines.append(f"{name}\t{_sha256(d / name)}\t{text.count(chr(10)) - 1}\t9999-01-01a")
    (d / "thin_manifest.tsv").write_text("\n".join(lines) + "\n")
    return d


@pytest.fixture
def made_up_release(tmp_path: Path) -> Path:
    """A Dictionary release of invented genes, with its manifest."""
    return write_release(tmp_path / "release", MADE_UP_RELEASE)


@pytest.fixture
def made_up_partners(tmp_path: Path) -> Path:
    """Partner gene tables of invented genes, with their manifest."""
    import gzip

    d = tmp_path / "partners_v1"
    d.mkdir()
    lines = ["kind\tname\trows\tbytes\tsha256"]
    for table, text in MADE_UP_PARTNERS.items():
        name = f"partner_{table}.tsv.gz"
        (d / name).write_bytes(gzip.compress(text.encode()))
        lines.append(f"file\t{name}\t0\t{(d / name).stat().st_size}\t{_sha256(d / name)}")
    (d / "MANIFEST.tsv").write_text("\n".join(lines) + "\n")
    return d


@pytest.fixture
def made_up_release_with_partners(made_up_release: Path, made_up_partners: Path) -> Path:
    """The made-up release carrying the partner gene tables, listed in its manifest."""
    import shutil

    manifest = made_up_release / "thin_manifest.tsv"
    lines = manifest.read_text().splitlines()
    for src in sorted(made_up_partners.iterdir()):
        shutil.copy(src, made_up_release / src.name)
    partner_manifest = made_up_release / "MANIFEST.tsv"
    rows = partner_manifest.read_text().splitlines()
    partner_manifest.write_text(
        "\n".join([rows[0], "version\tpartners_v1\t\t\t", *rows[1:]]) + "\n"
    )
    for src in sorted(made_up_partners.iterdir()):
        path = made_up_release / src.name
        lines.append(f"{src.name}\t{_sha256(path)}\t0\t9999-01-01a")
    manifest.write_text("\n".join(lines) + "\n")
    return made_up_release


# -- made-up release for copy-number matching ----------------------------------
#
# GENEA (four exons, transcript TXA / NM_A) and GENEB (four exons, TXB / NM_B) on
# chromosome 1; an intragenic deletion of GENEB exons 2-3; one arm, one band, one
# enhancer and one allelic-imbalance region.

_CN_EXONS = (
    "build\tsymbol\ttranscript_id\trefseq_equivalent\ttranscript_role\tchr\tstrand\texon_number"
    "\tstart\tend\n"
    "hg19\tGENEA\tTXA\tNM_A\tgrch37_model\t1\t+\t1\t1000\t1100\n"
    "hg19\tGENEA\tTXA\tNM_A\tgrch37_model\t1\t+\t2\t2000\t2100\n"
    "hg19\tGENEA\tTXA\tNM_A\tgrch37_model\t1\t+\t3\t3000\t3100\n"
    "hg19\tGENEA\tTXA\tNM_A\tgrch37_model\t1\t+\t4\t4000\t4100\n"
    "hg19\tGENEB\tTXB\tNM_B\tgrch37_model\t1\t-\t4\t5100\t5150\n"
    "hg19\tGENEB\tTXB\tNM_B\tgrch37_model\t1\t-\t3\t5300\t5350\n"
    "hg19\tGENEB\tTXB\tNM_B\tgrch37_model\t1\t-\t2\t5500\t5550\n"
    "hg19\tGENEB\tTXB\tNM_B\tgrch37_model\t1\t-\t1\t5700\t5750\n"
)
_CN_INTERVALS = (
    "build\titem_id\tsymbol\tsv_class\tregion\ttranscript_id\trefseq_equivalent\tchr"
    "\tevent_exons\tevent_start\tevent_end\tbreakend_a_start\tbreakend_a_end\tbreakend_b_start"
    "\tbreakend_b_end\tbreakend_rule\n"
    "hg19\tGENEB.sv.001\tGENEB\tintragenic_deletion\texons 2-3\tTXB\tNM_B\t1\t2-3\t5300\t5550"
    "\t5151\t5299\t5551\t5699\ttwo_breakends_in_intervals\n"
)
_CN_REGIONS = (
    "item_id\tname\ttype\tcytobands\thg19_chr\thg19_start\thg19_end\thg38_chr\thg38_start"
    "\thg38_end\tevent\n"
    "R.arm\t1p loss\tarm\t1p*\t1\t1\t100000\t1\t1\t100000\tloss\n"
    "R.band\t1p99 loss\tband\t1p99\t1\t6000\t7000\t1\t6000\t7000\tloss\n"
    "R.enh\tGENEA upstream enhancer\tenhancer\t1p99\t1\t500\t900\t1\t500\t900\tamplification\n"
    "R.loh\t1p99 allelic imbalance\tcustom\t1p99\t1\t1\t100000\t1\t1\t100000\tloh\n"
)
MADE_UP_CN_RELEASE = {
    **MADE_UP_RELEASE,
    "dictionary_exons_hg19.tsv": _CN_EXONS,
    "dictionary_sv_intervals_hg19.tsv": _CN_INTERVALS,
    "dictionary_lof_items.tsv": (
        "item_id\tsymbol\ttranscript\tlof_consequences\n"
        "GENEA.lof.001\tGENEA\tNM_A\tintragenic_breakpoint;deletion;homozygous_deletion\n"
    ),
    "dictionary_cnv.tsv": (
        "item_id\tsymbol\tevent\n"
        "GENEA.amp.001\tGENEA\tamplification\n"
        "GENEA.hd.001\tGENEA\thomozygous_deletion\n"
    ),
    "dictionary_regions.tsv": _CN_REGIONS,
}


@pytest.fixture
def made_up_cn_release(tmp_path: Path) -> Path:
    """A Dictionary release of invented genes and regions for copy-number matching."""
    return write_release(tmp_path / "cn_release", MADE_UP_CN_RELEASE)

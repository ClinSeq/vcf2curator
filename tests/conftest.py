"""Shared pytest fixtures."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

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
_EXON_HEAD = "transcript_role\tsymbol\tchr\tstart\tend\texon_number\tmodel_exon_number\n"
_EXONS_HG19 = (
    _EXON_HEAD + "grch37_model\tGENEA\t1\t1000\t1100\t1\t1\n"
    "grch37_model\tGENEA\t1\t2000\t2100\t2\t2\n"
    "other\tGENEA\t1\t3000\t3100\t3\t3\n"
    "grch37_model\tGENEA\t1\t4000\t4100\t\t4\n"
    "grch37_model\tGENEB\t1\t5500\t5600\t1\t1\n"
)
_INTRON_HEAD = (
    "transcript_role\tsymbol\tchr\tstart\tend\tintron_number\tmodel_intron_number\tphase\n"
)
_INTRONS_HG19 = (
    _INTRON_HEAD + "grch37_model\tGENEA\t1\t1101\t1999\t1\t1\t1\n"
    "grch37_model\tGENEA\t1\t2101\t3999\t2\t2\t2\n"
)
_EXONS_HG38 = (
    "transcript_role\tsymbol\tchr\tstart\tend\texon_number\nmane_select\tGENEA\t1\t1000\t1100\t1\n"
)
_INTRONS_HG38 = (
    "transcript_role\tsymbol\tchr\tstart\tend\tintron_number\tphase\n"
    "mane_select\tGENEA\t1\t1101\t1999\t1\t1\n"
)
MADE_UP_RELEASE = {
    "dictionary_genes.tsv": "symbol\thgnc_id\nGENEA\tHGNC:1\nGENEB\tHGNC:2\n",
    "dictionary_gene_loci_hg19.tsv": _LOCI,
    "dictionary_gene_loci_hg38.tsv": _LOCI,
    "dictionary_exons_hg19.tsv": _EXONS_HG19,
    "dictionary_introns_hg19.tsv": _INTRONS_HG19,
    "dictionary_exons_hg38.tsv": _EXONS_HG38,
    "dictionary_introns_hg38.tsv": _INTRONS_HG38,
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


@pytest.fixture
def made_up_release(tmp_path: Path) -> Path:
    """A Dictionary release of invented genes, with its manifest."""
    d = tmp_path / "release"
    d.mkdir()
    lines = ["file\tsha256\trows\tthin_version"]
    for name, text in MADE_UP_RELEASE.items():
        (d / name).write_text(text)
        lines.append(f"{name}\t{_sha256(d / name)}\t{text.count(chr(10)) - 1}\t9999-01-01a")
    (d / "thin_manifest.tsv").write_text("\n".join(lines) + "\n")
    return d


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

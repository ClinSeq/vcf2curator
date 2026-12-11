"""Tests for the SNV/indel VCF parser."""

from __future__ import annotations

from pathlib import Path

import pysam
import pytest

from vcf2curator.annotations.aminoacid import tri_to_single_aa
from vcf2curator.commands.snvs import SnvParser, rs_ids
from vcf2curator.curator.schema import GERMLINE_COLUMNS, SOMATIC_COLUMNS, VcfType
from vcf2curator.exceptions import InputValidationError


def _somatic_parser(
    fixtures_dir: Path,
    tumor_name: str | None = "P-0001-T-01",
    normal_name: str | None = "P-0001-N-01",
) -> SnvParser:
    return SnvParser(
        vcftype=VcfType.SOMATIC,
        cgc_path=fixtures_dir / "cgc.tsv",
        tumor_name=tumor_name,
        normal_name=normal_name,
    )


def _germline_parser(fixtures_dir: Path) -> SnvParser:
    return SnvParser(
        vcftype=VcfType.GERMLINE,
        cgc_path=fixtures_dir / "cgc.tsv",
    )


def test_tri_to_single_aa() -> None:
    assert tri_to_single_aa("Val600Glu") == "V600E"
    assert tri_to_single_aa("Gln41Ter") == "Q41Ter"


def test_somatic_happy_path(fixtures_dir: Path) -> None:
    rows = list(_somatic_parser(fixtures_dir).parse(fixtures_dir / "somatic.vcf"))
    # Only the MODERATE-impact BRAF variant survives filtering; the LOW one drops.
    assert len(rows) == 1
    row = rows[0]
    assert set(row) == set(SOMATIC_COLUMNS)
    assert row["CHROM"] == "7"
    assert row["START"] == 140453135
    assert row["END"] == 140453136
    assert row["REF"] == "A"
    assert row["ALT"] == "T"
    assert row["GENE"] == "BRAF"
    assert row["IMPACT"] == "MODERATE"
    assert row["AMINO_ACID"] == "V600E"
    assert row["T_DP"] == 120
    assert row["T_ALT"] == 40
    assert row["T_VAF"] == pytest.approx(0.33)
    assert row["N_DP"] == 60
    assert row["N_ALT"] == 2
    assert row["CGC_ANN"] == "oncogene"
    assert "NUM_TOOLS" not in row
    assert row["RSID"] == "rs113488022"
    assert "OncoKB" not in row


def test_germline_happy_path(fixtures_dir: Path) -> None:
    rows = list(_germline_parser(fixtures_dir).parse(fixtures_dir / "germline.vcf"))
    # HIGH-impact stop_gained survives; non-pathogenic missense is filtered out.
    assert len(rows) == 1
    row = rows[0]
    assert set(row) == set(GERMLINE_COLUMNS)
    assert row["CHROM"] == "17"
    assert row["GENE"] == "BRCA1"
    assert row["IMPACT"] == "HIGH"
    assert row["N_DP"] == 30
    assert row["N_ALT"] == 15
    assert row["N_VAF"] == pytest.approx(0.5)
    assert row["T_VAF"] == pytest.approx(0.0)
    assert row["RSID"] == "rs80357065"
    assert row["CGC_ANN"] == "TSG"


def test_parse_without_csq_raises(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir)
    with pytest.raises(InputValidationError, match="CSQ"):
        list(parser.parse(fixtures_dir / "no_csq.vcf"))


def test_open_garbage_raises(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir)
    with pytest.raises(InputValidationError):
        list(parser.parse(fixtures_dir / "garbage.txt"))


def test_validate_ok(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir)
    parser.validate(fixtures_dir / "somatic.vcf")  # should not raise


def test_validate_rejects_missing_csq(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir)
    with pytest.raises(InputValidationError):
        parser.validate(fixtures_dir / "no_csq.vcf")


def _renamed_vcf(src: Path, dst: Path, renames: dict[str, str]) -> Path:
    text = src.read_text(encoding="utf-8")
    for old, new in renames.items():
        text = text.replace(old, new)
    dst.write_text(text, encoding="utf-8")
    return dst


def test_somatic_samples_come_from_given_names_not_naming_convention(
    fixtures_dir: Path, tmp_path: Path
) -> None:
    # Neutral names: nothing like "-N-" to infer tumor/normal from.
    vcf = _renamed_vcf(
        fixtures_dir / "somatic.vcf",
        tmp_path / "somatic.vcf",
        {"P-0001-N-01": "sampleA", "P-0001-T-01": "sampleB"},
    )
    row = next(_somatic_parser(fixtures_dir, "sampleB", "sampleA").parse(vcf))
    assert (row["T_DP"], row["N_DP"]) == (120, 60)

    # Swapping the names swaps the columns: assignment follows the options only.
    swapped = next(_somatic_parser(fixtures_dir, "sampleA", "sampleB").parse(vcf), None)
    assert swapped is not None
    assert (swapped["T_DP"], swapped["N_DP"]) == (60, 120)


@pytest.mark.parametrize(
    ("tumor", "normal"),
    [(None, None), ("P-0001-T-01", None), (None, "P-0001-N-01")],
)
def test_somatic_requires_both_names(
    fixtures_dir: Path, tumor: str | None, normal: str | None
) -> None:
    parser = _somatic_parser(fixtures_dir, tumor, normal)
    with pytest.raises(InputValidationError, match="--tumor-name and --normal-name"):
        list(parser.parse(fixtures_dir / "somatic.vcf"))


def test_unknown_sample_name_raises(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir, "NOPE", "P-0001-N-01")
    with pytest.raises(InputValidationError, match="not found in VCF header"):
        list(parser.parse(fixtures_dir / "somatic.vcf"))


def test_same_tumor_and_normal_name_raises(fixtures_dir: Path) -> None:
    parser = _somatic_parser(fixtures_dir, "P-0001-N-01", "P-0001-N-01")
    with pytest.raises(InputValidationError, match="must differ"):
        list(parser.parse(fixtures_dir / "somatic.vcf"))


def test_germline_with_explicit_normal_name(fixtures_dir: Path) -> None:
    parser = SnvParser(
        vcftype=VcfType.GERMLINE,
        cgc_path=fixtures_dir / "cgc.tsv",
        normal_name="P-0002-N-01",
    )
    rows = list(parser.parse(fixtures_dir / "germline.vcf"))
    assert len(rows) == 1
    assert rows[0]["N_DP"] == 30


def test_germline_tumor_name_without_normal_raises(fixtures_dir: Path) -> None:
    parser = SnvParser(
        vcftype=VcfType.GERMLINE,
        tumor_name="P-0002-N-01",
    )
    with pytest.raises(InputValidationError, match="without --normal-name"):
        list(parser.parse(fixtures_dir / "germline.vcf"))


def test_fixture_reproduces_mixed_header_failure(fixtures_dir: Path) -> None:
    # Guard: plain pysam must reject the fixture, or the next test proves nothing.
    with pytest.raises(OSError):
        with pysam.VariantFile(str(fixtures_dir / "somatic.mixed_header.vcf")) as vcf:
            for _ in vcf:
                pass


def test_mixed_header_vcf_parses_like_clean_vcf(fixtures_dir: Path) -> None:
    # Mutect2 declares SB as 4 integers; SAGE records carry one float. Unused
    # fields are relaxed in memory, so the rows match the clean fixture.
    parser = _somatic_parser(fixtures_dir)
    mixed = list(parser.parse(fixtures_dir / "somatic.mixed_header.vcf"))
    clean = list(parser.parse(fixtures_dir / "somatic.vcf"))
    assert mixed == clean
    assert len(mixed) == 1


def test_mistyped_used_field_raises_clean_error(fixtures_dir: Path, tmp_path: Path) -> None:
    # AD is read by snvs, so it is not relaxed: a float AD must fail cleanly.
    vcf = _renamed_vcf(
        fixtures_dir / "somatic.vcf", tmp_path / "bad_ad.vcf", {"120:80,40": "120:80.5,40"}
    )
    with pytest.raises(InputValidationError, match="Could not parse VCF"):
        list(_somatic_parser(fixtures_dir).parse(vcf))


@pytest.mark.parametrize(
    ("value", "sep", "expected"),
    [
        ("rs113488022&COSV56056643&COSM476", "&", "rs113488022"),
        ("COSV56056643", "&", ""),
        ("rs1;rs2;COSM476", ";", "rs1;rs2"),
        ("", "&", ""),
        (None, ";", ""),
    ],
)
def test_rs_ids_keeps_only_dbsnp_identifiers(value: str | None, sep: str, expected: str) -> None:
    assert rs_ids(value, sep) == expected


# -- with a Dictionary release ---------------------------------------------------

_CSQ_FORMAT = (
    "Allele|Consequence|IMPACT|SYMBOL|Gene|Feature|HGVSc|HGVSp|Amino_acids|Protein_position"
    "|CANONICAL|CLIN_SIG|Existing_variation|gnomADe_AF|gnomADg_AF|BrcaEx_ClinicalSignificance"
)


def _vcf(path: Path, samples: list[str], records: list[str]) -> Path:
    header = [
        "##fileformat=VCFv4.2",
        f'##INFO=<ID=CSQ,Number=.,Type=String,Description="VEP. Format: {_CSQ_FORMAT}">',
        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">',
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
        "##contig=<ID=1>",
        "#" + "\t".join(["CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"]),
    ]
    header[-1] += "\t" + "\t".join(samples)
    path.write_text("\n".join(header + records) + "\n")
    return path


def _record(pos: int, ref: str, alt: str, csq: str, genotypes: str) -> str:
    return f"1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\tCSQ={alt}|{csq}\tDP:AD\t{genotypes}"


def test_somatic_with_dictionary(tmp_path: Path, made_up_small_release: Path) -> None:
    from vcf2curator.dictionary import read_release

    records = [
        _record(
            1050, "C", "T",
            "missense_variant|MODERATE|GENEA|G1|TXA.1|TXA.1:c.1799T>A|ENSPA.1:p.Val600Glu"
            "|V/E|600/766|YES|||||", "60:60,0\t100:80,20",
        ),
        _record(500, "C", "T", "upstream_gene_variant|MODIFIER|GENEA|G1|TXA.1|||||YES|||||",
                "60:60,0\t100:80,20"),
        _record(1060, "G", "A", "synonymous_variant|LOW|GENEA|G1|TXA.1|||||YES|||||",
                "60:60,0\t100:80,20"),
    ]  # fmt: skip
    vcf = _vcf(tmp_path / "s.vcf", ["N", "T"], records)
    parser = SnvParser(
        vcftype=VcfType.SOMATIC,
        tumor_name="T",
        normal_name="N",
        dictionary=read_release(made_up_small_release),
    )
    rows = {r["START"] + 1: r for r in parser.parse(vcf)}
    assert sorted(rows) == [500, 1050]
    assert (rows[1050]["HOTSPOT"], rows[1050]["ASSESSMENT"], rows[1050]["CURATE"]) == (
        "Hotspot",
        "HOTSPOT",
        "GENEA V600E",
    )
    assert rows[500]["CURATE"] == "GENEA promoter hotspot"
    assert all(r["CGC_ANN"] == "" for r in rows.values())


def test_without_dictionary_assessment_is_empty(fixtures_dir: Path) -> None:
    rows = list(_somatic_parser(fixtures_dir).parse(fixtures_dir / "somatic.vcf"))
    assert [r["ASSESSMENT"] for r in rows] == [""]


def test_whole_genome_germline_gene_gate_from_dictionary(
    tmp_path: Path, made_up_small_release: Path
) -> None:
    from vcf2curator.dictionary import read_release

    records = [
        _record(2050, "C", "T", "stop_gained|HIGH|GENEA|G1|TXA.1|||||YES|||||", "30:15,15"),
        _record(9000, "C", "T", "stop_gained|HIGH|OTHER|G2|TXO.1|||||YES|||||", "30:15,15"),
    ]
    vcf = _vcf(tmp_path / "g.vcf", ["N"], records)
    release = read_release(made_up_small_release)
    rows = list(SnvParser(vcftype=VcfType.GERMLINE, wgs=True, dictionary=release).parse(vcf))
    assert [(r["GENE"], r["ASSESSMENT"]) for r in rows] == [("GENEA", "HOTSPOT")]
    assert list(SnvParser(vcftype=VcfType.GERMLINE, wgs=True).parse(vcf)) == []


def test_curate_is_matched_on_cancer_type_not_file_name(fixtures_dir: Path, tmp_path: Path) -> None:
    curation = tmp_path / "curation.csv"
    curation.write_text(
        "prefix,gene,type,comment\nPANCANCER,BRAF,somatic,pan note\nSARC,BRAF,somatic,sarc note\n"
    )
    # A file name that the old rule would have read as the SARC project.
    vcf = tmp_path / "SARC-P-0001.vcf"
    vcf.write_text((fixtures_dir / "somatic.vcf").read_text())

    def curate(**kwargs: str) -> str:
        parser = _somatic_parser(fixtures_dir)
        parser.curation_path = curation
        for key, value in kwargs.items():
            setattr(parser, key, value)
        (row,) = parser.parse(vcf)
        return str(row["CURATE"])

    assert curate() == "BRAF pan note"
    assert curate(cancer_type="SARC") == "BRAF sarc note"

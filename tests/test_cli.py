"""End-to-end CLI tests using Typer's CliRunner."""

from __future__ import annotations

from pathlib import Path

import pytest
from typer.testing import CliRunner

from vcf2curator.cli import app
from vcf2curator.curator.schema import (
    QC_PANEL_COLUMNS,
    QC_WGS_COLUMNS,
    SOMATIC_COLUMNS,
    SV_COLUMNS,
)

runner = CliRunner()


def test_version() -> None:
    result = runner.invoke(app, ["--version"])
    assert result.exit_code == 0
    assert "vcf2curator" in result.stdout


def test_snvs_end_to_end(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.curator.tsv"
    result = runner.invoke(
        app,
        [
            "snvs",
            "--input",
            str(fixtures_dir / "somatic.vcf"),
            "--output",
            str(out),
            "--vcftype",
            "somatic",
            "--tumor-name",
            "P-0001-T-01",
            "--normal-name",
            "P-0001-N-01",
            "--cgc",
            str(fixtures_dir / "cgc.tsv"),
        ],
    )
    assert result.exit_code == 0, result.stdout
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(SOMATIC_COLUMNS)
    assert len(lines) == 2  # header + one kept variant


def test_snvs_uses_bundled_references_by_default(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.curator.tsv"
    result = runner.invoke(
        app,
        [
            "snvs",
            "--input",
            str(fixtures_dir / "somatic.vcf"),
            "--output",
            str(out),
            "--vcftype",
            "somatic",
            "--tumor-name",
            "P-0001-T-01",
            "--normal-name",
            "P-0001-N-01",
        ],
    )
    assert result.exit_code == 0, result.stdout
    header, row = (line.split("\t") for line in out.read_text(encoding="utf-8").splitlines())
    cells = dict(zip(header, row, strict=True))
    # BRAF V600E: a hotspot in the bundled tables. CGC is not bundled.
    assert cells["HOTSPOT"] == "Hotspot"
    assert cells["CGC_ANN"] == ""


def test_snvs_dry_run_writes_nothing(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.curator.tsv"
    result = runner.invoke(
        app,
        [
            "snvs",
            "--input",
            str(fixtures_dir / "somatic.vcf"),
            "--output",
            str(out),
            "--vcftype",
            "somatic",
            "--tumor-name",
            "P-0001-T-01",
            "--normal-name",
            "P-0001-N-01",
            "--dry-run",
        ],
    )
    assert result.exit_code == 0, result.stdout
    assert "dry-run" in result.stdout
    assert not out.exists()


def test_validate_ok(fixtures_dir: Path) -> None:
    result = runner.invoke(
        app,
        ["validate", "--input", str(fixtures_dir / "somatic.vcf")],
    )
    assert result.exit_code == 0


def test_validate_bad_input_exit_code(fixtures_dir: Path) -> None:
    result = runner.invoke(
        app,
        ["validate", "--input", str(fixtures_dir / "no_csq.vcf")],
    )
    assert result.exit_code == 3


def _svs_args(fixtures_dir: Path, out: Path, *extra: str) -> list[str]:
    return [
        "svs",
        "--input",
        str(fixtures_dir / "somatic.gridss.vcf"),
        "--output",
        str(out),
        "--vcftype",
        "somatic",
        "--cancer-type",
        "PROJ",
        "--genes",
        str(fixtures_dir / "sv_genes.bed"),
        "--exons",
        str(fixtures_dir / "sv_exons.bed"),
        "--cgc",
        str(fixtures_dir / "cgc.tsv"),
        *extra,
    ]


def test_svs_end_to_end_with_evidence_bam(fixtures_dir: Path, sv_bam: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.sv.tsv"
    evidence = tmp_path / "out.evidence.bam"
    args = _svs_args(
        fixtures_dir,
        out,
        "--targets",
        str(fixtures_dir / "sv_targets.bed"),
        "--curation-ann",
        str(fixtures_dir / "sv_curation.csv"),
        "--bam",
        str(sv_bam),
        "--evidence-bam",
        str(evidence),
    )
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.stdout
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(SV_COLUMNS)
    assert len(lines) == 1 + 5  # the DUP event fails SAME_START_READS
    assert evidence.exists()
    assert Path(str(evidence) + ".bai").exists()


@pytest.mark.parametrize(
    ("cancer_type", "expected"), [(None, set()), ("PROJ", {"BRCA1 check LOH"})]
)
def test_svs_curate_is_matched_on_cancer_type(
    fixtures_dir: Path, tmp_path: Path, cancer_type: str | None, expected: set[str]
) -> None:
    out = tmp_path / "out.sv.tsv"
    args = _svs_args(
        fixtures_dir,
        out,
        "--targets",
        str(fixtures_dir / "sv_targets.bed"),
        "--curation-ann",
        str(fixtures_dir / "sv_curation.csv"),
    )
    i = args.index("--cancer-type")
    del args[i : i + 2]  # the default, PANCANCER, has no row in the fixture table
    if cancer_type is not None:
        args += ["--cancer-type", cancer_type]
    assert runner.invoke(app, args).exit_code == 0
    lines = out.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    curate = {dict(zip(header, line.split("\t"), strict=True))["CURATE"] for line in lines[1:]}
    assert curate - {""} == expected


def test_svs_uses_bundled_references_by_default(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.sv.tsv"
    args = [a for a in _svs_args(fixtures_dir, out, "--wgs")]
    for option in ("--genes", "--exons"):
        i = args.index(option)
        del args[i : i + 2]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.stdout
    assert out.read_text(encoding="utf-8").splitlines()[0] == "\t".join(SV_COLUMNS)


def test_svs_dry_run_writes_nothing(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "out.sv.tsv"
    result = runner.invoke(app, _svs_args(fixtures_dir, out, "--wgs", "--dry-run"))
    assert result.exit_code == 0, result.stdout
    assert "[dry-run] 6 rows" in result.stdout
    assert not out.exists()


@pytest.mark.parametrize(
    "extra",
    [
        [],  # neither --targets nor --wgs
        ["--wgs", "--targets", "TARGETS"],  # both
        ["--wgs", "--evidence-bam", "out.bam"],  # evidence BAM without --bam
    ],
)
def test_svs_bad_option_combinations(fixtures_dir: Path, tmp_path: Path, extra: list[str]) -> None:
    extra = [str(fixtures_dir / "sv_targets.bed") if e == "TARGETS" else e for e in extra]
    out = tmp_path / "out.sv.tsv"
    result = runner.invoke(app, _svs_args(fixtures_dir, out, *extra))
    assert result.exit_code == 3
    assert not out.exists()


def _igv_inputs(tmp_path: Path) -> list[str]:
    bam = tmp_path / "P-1-T-01.bam"
    bam.write_text("x")
    (tmp_path / "P-1-T-01.bam.bai").write_text("x")
    vcf = tmp_path / "somatic.vcf"
    vcf.write_text("x")
    empty = tmp_path / "bins.bedGraph"
    empty.write_text("")
    return [
        "--blacklist",
        str(tmp_path / "consensusBlacklist.bed"),
        "--tumor-bam",
        str(bam),
        "--somatic-vcf",
        str(vcf),
        "--tumor-bins",
        str(empty),
    ]


def test_igv_session_snvs_then_relocate(tmp_path: Path) -> None:
    outdir = tmp_path / "igv" / "sample"
    args = ["igv-session", "snvs", "--outdir", str(outdir), *_igv_inputs(tmp_path)]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.output
    snv = outdir / "igv_session_snps.xml"
    assert str(tmp_path / "P-1-T-01.bam") in snv.read_text()
    assert "somatic.vcf" in snv.read_text()
    assert "bins.bedGraph" not in snv.read_text()  # empty input skipped
    # A reference file need not exist here; its path is written as given.
    assert f'<Resource path="{tmp_path}/consensusBlacklist.bed"/>' in snv.read_text()
    assert "--reference-dir" not in runner.invoke(app, ["igv-session", "snvs", "--help"]).output
    assert not (outdir / "igv_session_sv.xml").exists()

    result = runner.invoke(app, ["igv-relocate", str(snv), "--replace", f"{tmp_path}=/mnt/moved"])
    assert result.exit_code == 0, result.output
    assert "/mnt/moved/P-1-T-01.bam" in snv.read_text()
    assert str(tmp_path) not in snv.read_text()


def test_igv_session_svs_takes_its_own_bams(tmp_path: Path) -> None:
    outdir = tmp_path / "igv"
    evidence = tmp_path / "P-1-T-01.evidence.bam"
    evidence.write_text("x")
    reference_and_bam = _igv_inputs(tmp_path)[:4]  # --blacklist and --tumor-bam
    args = ["igv-session", "svs", "--outdir", str(outdir), *reference_and_bam]
    result = runner.invoke(app, [*args, "--tumor-evidence-bam", str(evidence)])
    assert result.exit_code == 0, result.output
    sv = (outdir / "igv_session_sv.xml").read_text()
    assert str(evidence) in sv
    assert not (outdir / "igv_session_snps.xml").exists()


@pytest.mark.parametrize(
    ("subcommand", "option"),
    [("svs", "--somatic-vcf"), ("snvs", "--tumor-evidence-bam")],
)
def test_igv_session_rejects_other_sessions_options(
    tmp_path: Path, subcommand: str, option: str
) -> None:
    other = tmp_path / "other"
    other.write_text("x")
    args = ["igv-session", subcommand, "--outdir", str(tmp_path / "out")]
    args += ["--blacklist", str(tmp_path / "b.bed"), option, str(other)]
    result = runner.invoke(app, args)
    assert result.exit_code == 2


@pytest.mark.parametrize("subcommand", ["snvs", "svs"])
def test_igv_session_dry_run_writes_nothing(tmp_path: Path, subcommand: str) -> None:
    outdir = tmp_path / "out"
    inputs = _igv_inputs(tmp_path)[:4]  # --blacklist and --tumor-bam
    args = ["igv-session", subcommand, "--outdir", str(outdir), "--dry-run", *inputs]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.output
    assert not outdir.exists()


@pytest.mark.parametrize("subcommand", ["snvs", "svs"])
def test_igv_session_without_inputs_fails(tmp_path: Path, subcommand: str) -> None:
    args = ["igv-session", subcommand, "--outdir", str(tmp_path / "out")]
    # Reference files alone are not inputs.
    result = runner.invoke(app, [*args, "--blacklist", str(tmp_path / "b.bed")])
    assert result.exit_code == 3


def test_igv_relocate_dry_run_and_bad_replace(tmp_path: Path) -> None:
    session = tmp_path / "s.xml"
    original = '<Session><Resources><Resource path="/a/x.bam"/></Resources></Session>'
    session.write_text(original)
    result = runner.invoke(app, ["igv-relocate", str(session), "--replace", "/a=/b", "--dry-run"])
    assert result.exit_code == 0, result.output
    assert session.read_text() == original

    result = runner.invoke(app, ["igv-relocate", str(session), "--replace", "/a"])
    assert result.exit_code == 3


def _qc_args(qc_dir: Path, role: str, metrics: str = "hsmetrics") -> list[str]:
    """Return the options for one sample, using the tumor/normal fixture files."""
    args = [
        f"--{role}-name",
        f"P-0001-{role[0].upper()}-01",
        f"--{role}-{metrics}",
        str(qc_dir / f"{role}.{metrics}.txt"),
        f"--{role}-insertsize",
        str(qc_dir / f"{role}.insertsize.txt"),
        f"--{role}-contest",
        str(qc_dir / f"{role}.contest.txt"),
    ]
    if metrics == "hsmetrics":
        args += [f"--{role}-markdup", str(qc_dir / f"{role}.markdup.txt")]
    return args


def _without(args: list[str], option: str) -> list[str]:
    i = args.index(option)
    return args[:i] + args[i + 2 :]


def test_qc_panel_tumor_normal(fixtures_dir: Path, tmp_path: Path) -> None:
    qc_dir = fixtures_dir / "qc"
    out = tmp_path / "case.qc.txt"
    args = [
        *_qc_args(qc_dir, "tumor"),
        "--tumor-msings",
        str(qc_dir / "tumor.MSI_Analysis.txt"),
        *_qc_args(qc_dir, "normal"),
    ]
    result = runner.invoke(app, ["qc", "-o", str(out), *args])
    assert result.exit_code == 0, result.stdout
    lines = out.read_text(encoding="utf-8").splitlines()
    assert lines[0] == "\t".join(QC_PANEL_COLUMNS)
    assert [line.split("\t")[0] for line in lines[1:]] == ["P-0001-T-01", "P-0001-N-01"]
    assert lines[2].endswith("\tNA")  # normal has no mSINGS file


def test_qc_wgs_tumor_only(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "case.qc.txt"
    args = _qc_args(fixtures_dir / "qc", "tumor", "wgsmetrics")
    result = runner.invoke(app, ["qc", "-o", str(out), *args])
    assert result.exit_code == 0, result.stdout
    assert out.read_text(encoding="utf-8").splitlines() == [
        "\t".join(QC_WGS_COLUMNS),
        "P-0001-T-01\t61.234\t1.21\t0.3\t168",
    ]


def test_qc_dry_run_writes_nothing(fixtures_dir: Path, tmp_path: Path) -> None:
    out = tmp_path / "case.qc.txt"
    args = ["qc", "-o", str(out), "--dry-run", *_qc_args(fixtures_dir / "qc", "tumor")]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.stdout
    assert "[dry-run] 1 rows" in result.stdout
    assert not out.exists()


@pytest.mark.parametrize(
    "case",
    [
        "no_tumor_name",
        "no_metrics",
        "both_metrics",
        "panel_without_markdup",
        "normal_incomplete",
        "mixed_modes",
        "markdup_with_wgs",
    ],
)
def test_qc_bad_option_combinations(fixtures_dir: Path, tmp_path: Path, case: str) -> None:
    qc_dir = fixtures_dir / "qc"
    tumor = _qc_args(qc_dir, "tumor")
    tumor_wgs = _qc_args(qc_dir, "tumor", "wgsmetrics")
    args = {
        "no_tumor_name": _without(tumor, "--tumor-name"),
        "no_metrics": _without(tumor, "--tumor-hsmetrics"),
        "both_metrics": [*tumor, "--tumor-wgsmetrics", str(qc_dir / "tumor.wgsmetrics.txt")],
        "panel_without_markdup": _without(tumor, "--tumor-markdup"),
        "normal_incomplete": [*tumor, "--normal-name", "P-0001-N-01"],
        "mixed_modes": [*tumor_wgs, *_qc_args(qc_dir, "normal")],
        "markdup_with_wgs": [*tumor_wgs, "--tumor-markdup", str(qc_dir / "tumor.markdup.txt")],
    }[case]
    out = tmp_path / "case.qc.txt"
    result = runner.invoke(app, ["qc", "-o", str(out), *args])
    assert result.exit_code == 3, result.stdout
    assert not out.exists()


def test_svs_with_dictionary_names_exons(
    fixtures_dir: Path, tmp_path: Path, made_up_release_with_partners: Path
) -> None:
    out = tmp_path / "out.sv.tsv"
    args = _svs_args(fixtures_dir, out, "--wgs", "--dictionary", str(made_up_release_with_partners))
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.stdout
    assert "GENEA ex1\tGENEA ex2" in out.read_text(encoding="utf-8")


_DICTIONARY_VCF = """##fileformat=VCFv4.2
##INFO=<ID=EVENT,Number=1,Type=String,Description="Event ID">
##INFO=<ID=MATEID,Number=.,Type=String,Description="Mate breakend ID">
##INFO=<ID=VF,Number=1,Type=Integer,Description="Supporting fragments">
##INFO=<ID=TAF,Number=.,Type=Float,Description="Tumour allele fraction">
##INFO=<ID=BPNAMES,Number=.,Type=String,Description="Supporting read names">
##contig=<ID=1,length=20000>
##contig=<ID=2,length=50000>
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
2\t11000\tfus_o\tA\tA[1:3050[\t500\tPASS\tEVENT=fus;MATEID=fus_h;VF=30;TAF=0.2
1\t3050\tfus_h\tA\t]2:11000]A\t500\tPASS\tEVENT=fus;MATEID=fus_o;VF=30;TAF=0.2
1\t1050\tlow_o\tA\tA[1:2050[\t500\tPASS\tEVENT=low;MATEID=low_h;VF=5;TAF=0.1
1\t2050\tlow_h\tA\t]1:1050]A\t500\tPASS\tEVENT=low;MATEID=low_o;VF=5;TAF=0.1
1\t5000\tdel_o\tA\tA[1:5800[\t500\tPASS\tEVENT=del;MATEID=del_h;VF=20;TAF=0.3
1\t5800\tdel_h\tA\t]1:5000]A\t500\tPASS\tEVENT=del;MATEID=del_o;VF=20;TAF=0.3
1\t1500\ttra_o\tA\tA[2:25000[\t500\tPASS\tEVENT=tra;MATEID=tra_h;VF=40;TAF=0.4
2\t25000\ttra_h\tA\t]1:1500]A\t500\tPASS\tEVENT=tra;MATEID=tra_o;VF=40;TAF=0.4
"""


def _svs_dictionary_rows(tmp_path: Path, release: Path) -> list[dict[str, str]]:
    vcf = tmp_path / "dictionary.gridss.vcf"
    vcf.write_text(_DICTIONARY_VCF)
    exons = tmp_path / "exons.bed"
    exons.write_text("1\t1000\t1100\n1\t2000\t2100\n1\t5500\t5600\n")
    out = tmp_path / "out.sv.tsv"
    args = [
        "svs",
        "-i",
        str(vcf),
        "-o",
        str(out),
        "--vcftype",
        "somatic",
        "--cancer-type",
        "PROJ",
        "--wgs",
        "--exons",
        str(exons),
        "--dictionary",
        str(release),
    ]
    result = runner.invoke(app, args)
    assert result.exit_code == 0, result.stdout
    lines = out.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]


def test_svs_release_without_partner_tables_places_on_its_own_genes(
    tmp_path: Path, made_up_release: Path
) -> None:
    by_start = {
        (r["CHROM_A"], r["START_A"]): r for r in _svs_dictionary_rows(tmp_path, made_up_release)
    }
    # GENEC is a partner gene only: without the partner tables the fusion is not read.
    assert "GENEC" not in by_start[("2", "11000")]["CURATE"]
    assert by_start[("1", "4999")]["CURATE"] == "GENEB activation"


def test_svs_with_dictionary_fills_curate_and_assessment(
    tmp_path: Path, made_up_release_with_partners: Path
) -> None:
    rows = _svs_dictionary_rows(tmp_path, made_up_release_with_partners)
    by_start = {(r["CHROM_A"], r["START_A"]): r for r in rows}
    assert all(r["CGC_ANN"] == "" for r in rows)
    # Fusion GENEC::GENEA, in frame, orientation verified; one row per side of the translocation.
    fusion = by_start[("2", "11000")]
    # A translocation gives no loss-of-function reading (provisional threshold).
    assert fusion["CURATE"] == "GENEC::GENEA fusion [in_frame; verified]"
    assert (fusion["CURATOR"], fusion["ASSESSMENT"]) == ("YES", "FUSION")
    assert by_start[("1", "3050")]["ASSESSMENT"] == "FUSION"
    # Below the support floor: the reading is shown, ASSESSMENT is not prefilled.
    low = by_start[("1", "1049")]
    assert (low["CURATE"], low["ASSESSMENT"]) == ("GENEA inactivation", "")
    # An interval item reads as activation.
    deletion = by_start[("1", "4999")]
    assert (deletion["CURATE"], deletion["ASSESSMENT"]) == ("GENEB activation", "ACTIVATION")
    tra = by_start[("1", "1500")]
    assert (tra["CURATE"], tra["ASSESSMENT"]) == ("", "")
    # Whole-genome CURATOR: a breakend in a Dictionary gene on either side.
    assert by_start[("2", "25000")]["CURATOR"] == "YES"


def test_svs_with_dictionary_curator_needs_a_dictionary_gene(
    tmp_path: Path, made_up_release: Path
) -> None:
    vcf = tmp_path / "away.gridss.vcf"
    vcf.write_text(
        _DICTIONARY_VCF.split("#CHROM")[0] + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "2\t20000\ta_o\tA\tA[2:30000[\t500\tPASS\tEVENT=a;MATEID=a_h;VF=30;TAF=0.2\n"
        "2\t30000\ta_h\tA\t]2:20000]A\t500\tPASS\tEVENT=a;MATEID=a_o;VF=30;TAF=0.2\n"
    )
    out = tmp_path / "out.sv.tsv"
    args = [
        "svs",
        "-i",
        str(vcf),
        "-o",
        str(out),
        "--vcftype",
        "somatic",
        "--cancer-type",
        "PROJ",
        "--wgs",
        "--dictionary",
        str(made_up_release),
    ]
    assert runner.invoke(app, args).exit_code == 0
    header, row = (line.split("\t") for line in out.read_text(encoding="utf-8").splitlines())
    assert dict(zip(header, row, strict=True))["CURATOR"] == "NO"


def test_svs_with_dictionary_panel_curator_needs_the_footprint(
    tmp_path: Path, made_up_release: Path
) -> None:
    vcf = tmp_path / "dictionary.gridss.vcf"
    vcf.write_text(_DICTIONARY_VCF)
    exons = tmp_path / "exons.bed"
    exons.write_text("1\t1000\t1100\n1\t2000\t2100\n1\t5500\t5600\n")
    targets = tmp_path / "targets.bed"
    targets.write_text("1\t5700\t5750\n")
    out = tmp_path / "out.sv.tsv"
    args = [
        "svs",
        "-i",
        str(vcf),
        "-o",
        str(out),
        "--vcftype",
        "somatic",
        "--cancer-type",
        "PROJ",
        "--targets",
        str(targets),
        "--exons",
        str(exons),
        "--dictionary",
        str(made_up_release),
    ]
    assert runner.invoke(app, args).exit_code == 0
    lines = out.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    rows = {
        (r["CHROM_A"], r["START_A"]): r
        for r in (dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:])
    }
    # A Dictionary-gene event with a breakend within 150 bp of a target.
    assert rows[("1", "4999")]["CURATOR"] == "YES"
    # A Dictionary-gene event with neither breakend near a target.
    assert rows[("1", "1049")]["CURATOR"] == "NO"


def test_svs_with_dictionary_panel_curator_counts_a_breakend_outside_genes(
    tmp_path: Path, made_up_release: Path
) -> None:
    # A translocation with one breakend near a target, upstream of every release gene.
    vcf = tmp_path / "upstream.gridss.vcf"
    vcf.write_text(
        _DICTIONARY_VCF.split("#CHROM")[0] + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "1\t8000\tup_o\tA\tA[2:40000[\t500\tPASS\tEVENT=up;MATEID=up_h;VF=30;TAF=0.2\n"
        "2\t40000\tup_h\tA\t]1:8000]A\t500\tPASS\tEVENT=up;MATEID=up_o;VF=30;TAF=0.2\n"
    )
    targets = tmp_path / "targets.bed"
    targets.write_text("1\t7950\t8050\n")
    out = tmp_path / "out.sv.tsv"
    args = [
        "svs",
        "-i",
        str(vcf),
        "-o",
        str(out),
        "--vcftype",
        "somatic",
        "--targets",
        str(targets),
        "--dictionary",
        str(made_up_release),
    ]
    assert runner.invoke(app, args).exit_code == 0
    lines = out.read_text(encoding="utf-8").splitlines()
    header = lines[0].split("\t")
    rows = [dict(zip(header, line.split("\t"), strict=True)) for line in lines[1:]]
    assert [r["CURATOR"] for r in rows] == ["YES", "YES"]

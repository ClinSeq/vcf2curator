"""Tests for the cnvs command."""

from __future__ import annotations

from pathlib import Path

from typer.testing import CliRunner

from vcf2curator.cli import app

runner = CliRunner()

# Jumble 0.7 columns; values invented.
_CNS = (
    "chromosome\tstart\tend\tband\tgene\tlog2\tdepth\tprobes\trelevance\n"
    "1\t800\t1050\t1p99\tGENEA\t0.512\t1.426\t4\t\n"
    "1\t1500\t2500\t1p99\tGENEA\t-0.731\t0.603\t9\tx\n"
    "1\t20000\t30000\t1p99\t-\t0\t1\t30\t\n"
)


def _run(tmp_path: Path, cns: str, *extra: str) -> tuple[int, str]:
    src = tmp_path / "s.cns"
    src.write_text(cns)
    out = tmp_path / "out.cns"
    result = runner.invoke(app, ["cnvs", "-i", str(src), "-o", str(out), *extra])
    return result.exit_code, out.read_text(encoding="utf-8") if out.exists() else ""


def test_dictionary_candidates_in_curate_every_column_kept(
    tmp_path: Path, made_up_cn_release: Path
) -> None:
    code, text = _run(tmp_path, _CNS, "--dictionary", str(made_up_cn_release))
    assert code == 0
    lines = text.splitlines()
    assert lines[0] == _CNS.splitlines()[0] + "\tcurate"
    for given, written in zip(_CNS.splitlines()[1:], lines[1:], strict=True):
        assert written.startswith(given + "\t")
    curate = [line.split("\t")[-1] for line in lines[1:]]
    assert curate == ["GENEA_upstream_enhancer GENEA", "GENEA", ""]


def test_existing_curate_is_replaced_in_place(tmp_path: Path, made_up_cn_release: Path) -> None:
    cns = "chromosome\tstart\tend\tgene\tlog2\tcurate\tprobes\n1\t800\t1050\tGENEA\t0.5\told\t4\n"
    code, text = _run(tmp_path, cns, "--dictionary", str(made_up_cn_release))
    assert code == 0
    assert text.splitlines()[1] == ("1\t800\t1050\tGENEA\t0.5\tGENEA_upstream_enhancer GENEA\t4")


def test_without_dictionary_curate_comes_from_the_curation_table(tmp_path: Path) -> None:
    curation = tmp_path / "curation.csv"
    curation.write_text("prefix,gene,type,comment\nPANCANCER,GENEA,somatic,check me\n")
    code, text = _run(tmp_path, _CNS, "--curation-ann", str(curation))
    assert code == 0
    assert [line.split("\t")[-1] for line in text.splitlines()[1:]] == [
        "GENEA check me",
        "GENEA check me",
        "",
    ]


def test_a_table_without_log2_is_refused(tmp_path: Path) -> None:
    code, text = _run(tmp_path, "chromosome\tstart\tend\tgene\n1\t1\t2\tX\n")
    assert code == 3
    assert text == ""


def test_cancer_type_selects_the_curation_rows(tmp_path: Path) -> None:
    curation = tmp_path / "curation.csv"
    curation.write_text(
        "prefix,gene,type,comment\nPANCANCER,GENEA,somatic,pan\nSARC,GENEA,somatic,sarc\n"
    )
    code, text = _run(tmp_path, _CNS, "--curation-ann", str(curation), "--cancer-type", "SARC")
    assert code == 0
    assert [line.split("\t")[-1] for line in text.splitlines()[1:]] == [
        "GENEA sarc",
        "GENEA sarc",
        "",
    ]

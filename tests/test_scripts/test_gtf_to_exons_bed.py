"""Tests for scripts/gtf_to_exons_bed.py."""

from __future__ import annotations

import importlib.util
from pathlib import Path

_SCRIPT = Path(__file__).parents[2] / "scripts" / "gtf_to_exons_bed.py"
_spec = importlib.util.spec_from_file_location("gtf_to_exons_bed", _SCRIPT)
assert _spec is not None and _spec.loader is not None
gtf_to_exons_bed = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gtf_to_exons_bed)


def _gtf_row(chrom: str, start: int, end: int, feature: str = "exon") -> str:
    return f'{chrom}\tensembl\t{feature}\t{start}\t{end}\t.\t+\t.\tgene_id "G";\n'


def test_convert_merges_sorts_and_shifts_to_bed(tmp_path: Path) -> None:
    gtf = tmp_path / "in.gtf"
    gtf.write_text(
        "#!genome-build GRCh37\n"
        + _gtf_row("X", 50, 60)
        + _gtf_row("2", 1, 10)
        + _gtf_row("10", 5, 8)
        + _gtf_row("2", 5, 20)  # overlaps 1-10
        + _gtf_row("2", 21, 30, "three_prime_utr")  # touches 5-20 once shifted
        + _gtf_row("2", 40, 45)
        + _gtf_row("GL000191.1", 1, 2),
        encoding="utf-8",
    )
    bed = tmp_path / "out.bed"
    assert gtf_to_exons_bed.convert(gtf, bed) == (7, 5)
    assert bed.read_text(encoding="utf-8").splitlines() == [
        "2\t0\t30",
        "2\t39\t45",
        "10\t4\t8",
        "X\t49\t60",
        "GL000191.1\t0\t2",
    ]

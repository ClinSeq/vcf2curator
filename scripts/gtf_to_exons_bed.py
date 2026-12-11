"""Convert an exons GTF into the merged exons BED bundled for ``svs --exons``.

Usage: python scripts/gtf_to_exons_bed.py <exons.gtf> <out.bed>

- ``svs`` only checks whether an SV span overlaps any exon, so overlapping or
  touching intervals are merged per chromosome; overlap answers are unchanged.
- All GTF rows are used, as in the legacy script (UTR rows lie within exons).
- GTF is 1-based inclusive, BED 0-based half-open: BED start = GTF start - 1.
- Sorted by chromosome (1-22, X, Y, MT, then others), then start.
"""

from __future__ import annotations

import sys
from collections import defaultdict
from pathlib import Path


def _chrom_key(chrom: str) -> tuple[int, int, str]:
    name = chrom.removeprefix("chr")
    if name.isdigit():
        return (0, int(name), "")
    order = {"X": 23, "Y": 24, "MT": 25, "M": 25}
    return (0, order[name], "") if name in order else (1, 0, name)


def convert(gtf: Path, bed: Path) -> tuple[int, int]:
    """Write the merged BED; return (GTF rows read, BED intervals written)."""
    intervals: dict[str, list[tuple[int, int]]] = defaultdict(list)
    rows = 0
    with gtf.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t", 5)
            intervals[fields[0]].append((int(fields[3]) - 1, int(fields[4])))
            rows += 1

    written = 0
    with bed.open("w", encoding="utf-8", newline="\n") as out:
        for chrom in sorted(intervals, key=_chrom_key):
            merged: list[list[int]] = []
            for start, end in sorted(intervals[chrom]):
                if merged and start <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], end)
                else:
                    merged.append([start, end])
            out.writelines(f"{chrom}\t{start}\t{end}\n" for start, end in merged)
            written += len(merged)
    return rows, written


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    n_in, n_out = convert(Path(sys.argv[1]), Path(sys.argv[2]))
    print(f"{n_in} GTF rows -> {n_out} merged intervals")

"""Bundled annotation reference files, used as CLI defaults.

Each file carries its own version in its file name. To update one, add the new
file here and point its entry in ``_FILES`` at it.
"""

from __future__ import annotations

from importlib.resources import files
from pathlib import Path
from typing import Literal

ReferenceName = Literal["cgc", "curation", "hotspot_snv", "hotspot_indel", "genes", "exons"]

_FILES: dict[ReferenceName, str] = {
    "cgc": "variant_annotation_for_curator_v1_2023-02-17.txt",
    "curation": "curation_table_v4_20260227.csv",
    "hotspot_snv": "cancer_hotspot_v2_snv.csv",
    "hotspot_indel": "cancer_hotspot_v2_indel.csv",
    "genes": "human_grch37_87.bed",
    # Built from Homo_sapiens.GRCh37.87.exons-only.gtf by scripts/gtf_to_exons_bed.py.
    "exons": "Homo_sapiens.GRCh37.87.exons-only.merged.bed",
}


def reference_path(name: ReferenceName) -> Path:
    """Return the path of a bundled reference file."""
    return Path(str(files(__name__).joinpath(_FILES[name])))


def default_label(name: ReferenceName) -> str:
    """Short ``--help`` label for a bundled default, e.g. ``bundled: <file>``."""
    return f"bundled: {_FILES[name]}"


DEFAULT_CGC = reference_path("cgc")
DEFAULT_CURATION = reference_path("curation")
DEFAULT_HOTSPOT_SNV = reference_path("hotspot_snv")
DEFAULT_HOTSPOT_INDEL = reference_path("hotspot_indel")
DEFAULT_GENES = reference_path("genes")
DEFAULT_EXONS = reference_path("exons")

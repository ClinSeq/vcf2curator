"""A made-up Dictionary release for small-variant matching.

GENEA on chromosome 1 (exons 1000-1100, 2000-2100, 3000-3100 of model transcript TXA,
declared RefSeq NM_A.2; alias OLDA) with one item per small-variant rule, one codon range
per consequence filter, and one loss-of-function item; GENEP on chromosome 2, a
pharmacogenomic gene with a two-component haplotype, one component carried by the
reference genome.
"""

from __future__ import annotations

import hashlib
from pathlib import Path

import pytest

_GENES = (
    "symbol\thgnc_id\tinput_symbols\tprev_symbols\taliases\tmane_refseq\tmane_ensembl\n"
    "GENEA\tHGNC:1\t\tOLDA\t\tNM_A.2\tENSTA.3\n"
    "GENEP\tHGNC:9\t\t\t\tNM_P.1\tENSTP.1\n"
)
_CORRECTIONS = "input_symbol\tcorrected_symbol\tsource\nGENAE\tGENEA\tlist\n"
_EXONS = (
    "build\tsymbol\ttranscript_id\trefseq_equivalent\tchr\tstrand\texon_number\tstart\tend\n"
    "hg19\tGENEA\tTXA.1\tNM_A.2\t1\t+\t1\t1000\t1100\n"
    "hg19\tGENEA\tTXA.1\tNM_A.2\t1\t+\t2\t2000\t2100\n"
    "hg19\tGENEA\tTXA.1\tNM_A.2\t1\t+\t3\t3000\t3100\n"
)
_SMALL = (
    "item_id\tsymbol\ttranscript\tspec_type\tspec\talt_set\tconsequence_filter\tlabel\n"
    "GENEA.001\tGENEA\tNM_A.2\texact_aa\tV600E\t\t\t\n"
    "GENEA.002\tGENEA\tNM_A.2\tresidue\tG12\tD|V\t\t\n"
    "GENEA.003\tGENEA\tNM_A.2\tcodon_range\t100-110\t\tinframe_indel\tloop deletions, class 2\n"
    "GENEA.008\tGENEA\tNM_A.2\tcodon_range\t200-210\t\tmissense\tdomain missense\n"
    "GENEA.009\tGENEA\tNM_A.2\tcodon_range\t300-310\t\ttruncating\tC-terminal frameshift\n"
    "GENEA.010\tGENEA\tNM_A.2\tcodon_range\t400-410\t\tany_protein_altering\tpseudokinase\n"
    "GENEA.011\tGENEA\tNM_A.2\tcodon_range\t500-510\t\tinframe_deletion\tloop deletions\n"
    "GENEA.012\tGENEA\tNM_A.2\tcodon_range\t700-710\t\tinframe_insertion\tloop insertions\n"
    "GENEA.004\tGENEA\tNM_A.2\texon\t2\t\ttruncating\texon 2 truncation\n"
    "GENEA.005\tGENEA\tNM_A.2\tconsequence_class\t*\t\thigh_impact\tC-terminal truncation\n"
    "GENEA.006\tGENEA\tNM_A.2\tsplice\texon3:acceptor\t\t\tsplice-site hotspot\n"
    "GENEA.007\tGENEA\tNM_A.2\tnucleotide\thg19:1:500:C:T\t\t\tpromoter hotspot\n"
    "GENEP.hap.002\tGENEP\tNM_P.1\thaplotype\t*2\t\t\tGENEP*2\n"
    "GENEP.nt.001\tGENEP\tNM_P.1\tnucleotide\thg19:2:700:A:G\t\t\tGENEP 700A>G\n"
)
_LOF = (
    "item_id\tsymbol\ttranscript\tlof_consequences\tnon_truncating_policy\n"
    "GENEA.lof.001\tGENEA\tNM_A.2\tstop_gained;frameshift;splice_canonical\tclinvar_pathogenic\n"
)
_TRUNCATION = (
    "build\trule_id\tsymbol\tchr\tstart\tend\ttruncation_rule\n"
    "hg19\tR1\tGENEA\t1\t2000\t2100\tnmd_escape\n"
)
_NUCLEOTIDE = (
    "build\titem_id\tsymbol\tchr\tpos\tref\talt\n"
    "hg19\tGENEA.007\tGENEA\t1\t500\tC\tT\n"
    "hg19\tGENEP.nt.001\tGENEP\t2\t700\tA\tG\n"
)
_SPLICE = (
    "build\tsymbol\titem_id\ttranscript_id\texon\tside\tchr\tstrand\twindow_start\twindow_end"
    "\tcanonical_1\tcanonical_2\textended_positions\textended_labels\n"
    "hg19\tGENEA\tGENEA.006\tTXA.1\t3\tacceptor\t1\t+\t2990\t3002\t2998\t2999\t2995;2996\t\n"
    "hg19\tGENEA\tGENEA.lof.001\tTXA.1\t2\tdonor\t1\t+\t2098\t2110\t2101\t2102\t2105\t\n"
)
_HAPLOTYPES = (
    "build\titem_id\tsymbol\tlabel\tn_components\tcomponent\tchr\tpos\tref\talt"
    "\tgenome_carries_alt\n"
    "hg19\tGENEP.hap.002\tGENEP\tGENEP*2\t2\t1\t2\t700\tA\tG\tno\n"
    "hg19\tGENEP.hap.002\tGENEP\tGENEP*2\t2\t2\t2\t800\tC\tT\tyes\n"
)
_HAPLOTYPE_REFERENCE = "build\titem_id\tsymbol\tlabel\nhg19\tGENEP.hap.002\tGENEP\tGENEP*2\n"

MADE_UP_SMALL_RELEASE = {
    "dictionary_genes.tsv": _GENES,
    "dictionary_symbol_corrections.tsv": _CORRECTIONS,
    "dictionary_exons_hg19.tsv": _EXONS,
    "dictionary_small_variants.tsv": _SMALL,
    "dictionary_lof_items.tsv": _LOF,
    "dictionary_lof_truncation_rules_hg19.tsv": _TRUNCATION,
    "dictionary_nucleotide_alleles_hg19.tsv": _NUCLEOTIDE,
    "dictionary_splice_regions_hg19.tsv": _SPLICE,
    "dictionary_haplotype_alleles_hg19.tsv": _HAPLOTYPES,
    "dictionary_haplotype_reference.tsv": _HAPLOTYPE_REFERENCE,
}


@pytest.fixture
def made_up_small_release(tmp_path: Path) -> Path:
    """The release above, with its manifest."""
    d = tmp_path / "small_release"
    d.mkdir()
    lines = ["file\tsha256\trows\tthin_version"]
    for name, text in MADE_UP_SMALL_RELEASE.items():
        (d / name).write_text(text)
        digest = hashlib.sha256((d / name).read_bytes()).hexdigest()
        lines.append(f"{name}\t{digest}\t{text.count(chr(10)) - 1}\t9999-01-01a")
    (d / "thin_manifest.tsv").write_text("\n".join(lines) + "\n")
    return d

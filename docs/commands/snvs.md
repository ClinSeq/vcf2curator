# snvs

Converts a VEP-annotated somatic or germline VCF into the SNV/indel Curator
table. The columns are listed under
[Output tables](../reference/output-tables.md#small-variants).

```bash
# Somatic panel VCF
vcf2curator snvs \
    --input  sample.somatic.vep.vcf \
    --output sample.somatic.tsv \
    --vcftype somatic \
    --tumor-name P-0001-T-01 --normal-name P-0001-N-01

# Germline VCF
vcf2curator snvs -i sample.germline.vep.vcf -o sample.germline.tsv \
    --vcftype germline
```

<!-- WGS (hidden for now)
```bash
# Germline whole-genome VCF
vcf2curator snvs -i sample.germline.vep.vcf -o sample.germline.tsv \
    --vcftype germline --wgs --cgc cancer_gene_census.tsv
```
-->


## Samples

Tumor and normal samples are never inferred from sample names.

=== "Somatic"

    `--tumor-name` and `--normal-name` are both required and must match
    sample names in the VCF header.

=== "Germline"

    Both names are optional. If given, they are used as they are
    (`--tumor-name` also needs `--normal-name`). Otherwise the first sample is
    the normal and an optional second sample is the tumor, which is used for
    `T_VAF`.

## Filtering

The defaults reproduce the behaviour of the legacy scripts.

| Option | Default | Effect |
|---|---|---|
| `--impact` (repeatable) | `HIGH`, `MODERATE` | VEP IMPACT values treated as actionable. |
| `--keep-filter` (repeatable) | somatic `PASS`; germline `PASS` | FILTER values kept. |
| `--include-splice` / `--no-include-splice` | on | Keep splice-region variants. |
| `--include-hotspot` / `--no-include-hotspot` | on | Keep hotspot variants (somatic). |

<!-- WGS (hidden for now)
| `--wgs` | off | Apply whole-genome filters. |
| `--wgs-min-alt` | `5` | Minimum tumor ALT reads for somatic WGS calls. |

!!! warning "Germline WGS needs `--cgc`"
    With `--vcftype germline --wgs`, only variants in Cancer Gene Census genes
    are kept. Without `--cgc` no rows pass, and a warning is logged.
-->

## Annotations

| Option | Default | Fills |
|---|---|---|
| `--hotspot-snv` | bundled `cancer_hotspot_v2_snv.csv` | `HOTSPOT` |
| `--hotspot-indel` | bundled `cancer_hotspot_v2_indel.csv` | `HOTSPOT` |
| `--curation-ann` | bundled `curation_table_v4_20260227.csv` | `CURATE` |
| `--cgc` | none (not bundled) | `CGC_ANN`, left empty without it |

`CURATE` takes the `--curation-ann` comments matched on `--cancer-type`
(default `PANCANCER`) and `--vcftype`. The cancer type is never taken from the
input file name.

See [Bundled reference files](../reference/reference-files.md) for how these
files are versioned and updated.

## Dictionary matching

With `--dictionary` (a Dictionary release) and
`--build` (`hg19` default, or `hg38`), every record is matched to the release's
small-variant and loss-of-function items. Haplotype items are matched too. The
hotspot tables, the curation table, `--cgc` and the built-in non-coding
hotspot loci are then not read.

```bash
vcf2curator snvs \
    --input  sample.somatic.vep.vcf \
    --output sample.somatic.tsv \
    --vcftype somatic \
    --tumor-name P-0001-T-01 --normal-name P-0001-N-01 \
    --dictionary /path/to/release --build hg19
```

| Column | Value |
|---|---|
| `HOTSPOT` | `Hotspot` for an exact match (protein change, also by its genomic allele on any transcript, or nucleotide allele). `Warmspot` for a rule match (residue, codon range, splice window, exon with consequence, consequence class). Never set from a loss-of-function item or a pharmacogenomic gene. |
| `ASSESSMENT` | `HOTSPOT` when `HOTSPOT` is set, otherwise `HIGH` when a loss-of-function item matched, otherwise empty. A match by an extended splice position alone is not prefilled. |
| `CURATE` | `<gene> <label>` for each matched item, and `<gene> loss of function`, joined by `,`. `<gene> loss of function [extended splice position]` is a substitution near a splice site, outside the two canonical bases. |
| `CGC_ANN` | Empty. |

An insertion or deletion near a splice site matches a loss-of-function item only
when it changes one of the two canonical splice bases.

Matching also changes which records are kept: a **somatic** record is kept
when the [filters](#filtering) keep it **or** any item matched, whatever its
FILTER value.

<!-- WGS (hidden for now)
- For **germline whole-genome** data, the gene check uses the release's genes
  instead of the Cancer Gene Census, so `--cgc` is not needed.
-->

!!! warning "Use the right build"
    `--build` defaults to `hg19` and is not checked against the VCF. Pass
    `--build hg38` for hg38 data, or matches are made against the wrong
    positions.

!!! note "Multi-allelic records"
    Only the first ALT allele of a record is matched. Split multi-allelic
    records (for example with `bcftools norm -m-`) before running `snvs` if
    your VCFs have them.

Without `--dictionary`, the output is the same as before, with an empty
`ASSESSMENT` column.

## How fields are read

- `RSID` keeps only dbSNP `rs` identifiers.
- The canonical transcript's CSQ entry is used, or the first entry if none is
  marked canonical.
- FORMAT and INFO header definitions that are not used are relaxed in memory
  to `Number=.,Type=String`, so a mistyped but unused field does not stop the
  run. The file itself is not modified.
- These fields are never relaxed: FORMAT `GT`, `DP`, `AD`, `AF`, `VAF`, `DP4`
  and INFO `CSQ`. If one of them is mistyped, the run fails with an input
  validation error.

## All options

!!! note
    No VCF index (`.tbi`/`.csi`) is needed. The htslib
    `Could not retrieve index file` message can be ignored.

| Option | Required | Description |
|---|---|---|
| `--input`, `-i` | yes | VEP-annotated VCF, plain or bgzipped. |
| `--output`, `-o` | yes | Destination Curator TSV. |
| `--vcftype` | yes | `somatic` or `germline`. |
| `--tumor-name` | somatic | Tumor sample name as in the VCF header. |
| `--normal-name` | somatic | Normal sample name as in the VCF header. |
| `--cgc` | | Cancer Gene Census TSV. |
| `--hotspot-snv` | | Cancer hotspot SNV CSV. |
| `--hotspot-indel` | | Cancer hotspot indel CSV. |
| `--curation-ann` | | Curation annotation CSV. |
| `--cancer-type` | | Cancer type matched against the curation table's `prefix` column (default `PANCANCER`). |
| `--impact` | | Actionable IMPACT values (repeatable). |
| `--keep-filter` | | FILTER values to keep (repeatable). |
| `--include-splice` / `--no-include-splice` | | Keep splice-region variants. |
| `--include-hotspot` / `--no-include-hotspot` | | Keep hotspot variants. |
| `--dictionary` | | Dictionary release directory. |
| `--build` | | Genome build of the VCF for `--dictionary`: `hg19` (default) or `hg38`. |
| `--dry-run` | | Parse and report counts without writing output. |

<!-- WGS (hidden for now)
| `--wgs` | | Apply whole-genome filters. |
| `--wgs-min-alt` | | Minimum tumor ALT reads (WGS). |
-->

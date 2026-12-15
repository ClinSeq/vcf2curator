# svs

Converts a GRIDSS structural variant VCF into the SV Curator table. The columns
are listed under [Output tables](../reference/output-tables.md#structural-variants).

```bash
# Panel data, with the SAME_START_READS filter and an evidence BAM
vcf2curator svs \
    --input  sample.gridss.vcf \
    --output sample.svs.somatic.tsv \
    --vcftype somatic \
    --cancer-type SARC \
    --targets capture_targets.bed \
    --bam tumor.bam --evidence-bam sample.sv.evidence.bam
```

<!-- WGS (hidden for now)
```bash
# Whole-genome data
vcf2curator svs -i sample.gridss.vcf -o sample.svs.tsv \
    --vcftype somatic --cancer-type SARC \
    --wgs --cgc cancer_gene_census.tsv
```
-->

## Which events are written

- Only `PASS` records are used.
- Single breakends are skipped, as are events touching a contig outside
  1–22, X and Y (with or without the `chr` prefix).
- Each event gets one row; a translocation (`TRA`) gets one row per breakend.
- `SVTYPE` (`DEL`, `DUP`, `INS`, `INV`, `TRA`) is derived from each record's
  breakend ALT with the same rules as StructuralVariantAnnotation's
  `simpleEventType`, so no R step is needed.
- `TOOL` is always `gridss`.

## Genes and annotations

| Column | Source |
|---|---|
| `GENE_A`, `GENE_B` | `--genes`, a BED file with the gene symbol in column 4 (bundled default). |
| `CGC_ANN` | `--cgc` (not bundled; empty without it). |
| `CURATE` | `--curation-ann`, matched on `--cancer-type` (default `PANCANCER`) and `--vcftype` (bundled default). |

### Dictionary placement

With `--dictionary` (a Dictionary release directory), `GENE_A` and `GENE_B`
name the exon or intron of each gene that holds the breakend, for example
`GENEA int3`. Several genes are joined by `/`.

- A release that carries the
  [partner gene tables](../reference/dictionary.md#partner-gene-tables) also
  places breakends in protein-coding genes outside its own genes. Without them,
  breakends are placed on the release's genes only, with one warning.
- `--build` (`hg19` default, or `hg38`) selects the genome build.
- A breakend in no such gene keeps its `--genes` name.
- The release is checked against its manifests.

### Dictionary matching

With `--dictionary`, each event is also matched to the release's fusion,
structural-variant (interval and flank-window) and loss-of-function items. The
matches fill the Curator columns, and the curation table is not used.

| Column | Value |
|---|---|
| `CURATE` | The readings, joined by `,`. See below. |
| `ASSESSMENT` | Prefilled with `FUSION`, `ACTIVATION` or `INACTIVATION`, in that order of precedence, on events with `CURATOR=YES` and at least 10 supporting reads. Empty otherwise. |
| `CGC_ANN` | Empty. |

The readings in `CURATE` are:

| Reading | From |
|---|---|
| `<5' gene>::<3' gene> fusion [<frame>; verified\|assumed]` | A fusion item. `verified` means the breakend orientations confirm the 5'→3' direction. |
| `<gene> activation` | An interval or flank-window item. |
| `<gene> inactivation` | A loss-of-function item. |

For example: `GENEC::GENEA fusion [in_frame; verified],GENEB activation`.

The frame is `in_frame`, `internal_start` (translation starts inside the gene
that carries the start), `five_prime_untranslated` (the other gene is joined
before its own coding start, so no reading frame crosses the junction),
`not_required` or `unknown`.

A duplication reads as an inactivation only when both breakends lie in the gene.
An event inside one coding exon does so only when its length shifts the reading
frame or is not known.

Germline events never read as a fusion. Interval matches whose placement is
ambiguous are left out.

Provisional thresholds
withhold matches that are mostly caller noise:

- no `INACTIVATION` from a translocation, or from an inversion shorter than
  1 kb;
- no flank-window match with any partner below 10 supporting reads.

Without `--dictionary`, the output is the same as before, with an empty
`ASSESSMENT` column.

## The CURATOR flag

`CURATOR` marks the events a curator should review. Pass the capture targets
with `--targets`.

<!-- WGS (hidden for now)
Always give exactly one of `--targets` (panel data) or `--wgs` (whole-genome data).
-->

A translocation is `YES` when either breakend lies within `--target-padding` bp
of a capture target. Any other event is `YES` when a capture target lies within
the event's span, padded by `--target-padding` bp. A breakend near a target
counts whether or not it lies in a gene. The rule is the same with
`--dictionary`, which fills `CURATE` and `ASSESSMENT` but not `CURATOR`.

<!-- WGS (hidden for now)
=== "Whole genome (`--wgs`)"

    An event is `YES` when either gene is in the Cancer Gene Census. Without
    `--cgc` every event is `NO`.

With `--dictionary` and `--wgs`, an event is `YES` when a breakend lies inside
a release gene.
-->

The flag is then set to `NO` for:

- germline events with fewer than `--germline-min-support` supporting reads;
- non-`TRA` events that overlap no exon in `--exons`.

## SAME_START_READS filter

With `--bam` (the BAM the SVs were called from), an event is dropped when its
supporting reads (from `INFO/BPNAMES`) mostly start at the same position, which
is a typical artefact. Add `--evidence-bam` to also write the supporting reads
to a sorted, indexed BAM for review in IGV.

| Option | Default | Effect |
|---|---|---|
| `--same-start-fraction` | `0.6` | Maximum share of reads at one start position. |
| `--min-distinct-reads` | `3` | Minimum number of distinct read start positions. |

## All options

!!! note
    No VCF index (`.tbi`/`.csi`) is needed. The htslib
    `Could not retrieve index file` message can be ignored.

| Option | Required | Default | Description |
|---|---|---|---|
| `--input`, `-i` | yes | | GRIDSS SV VCF, plain or bgzipped. |
| `--output`, `-o` | yes | | Destination Curator TSV. |
| `--vcftype` | yes | | `somatic` or `germline`. |
| `--targets` | yes | | Capture targets BED (panel data). |
| `--genes` | | bundled | Genes BED (chrom, start, end, symbol). |
| `--exons` | | bundled | Exons BED. |
| `--cgc` | | | Cancer Gene Census TSV. |
| `--curation-ann` | | bundled | Curation annotation CSV. |
| `--cancer-type` | | `PANCANCER` | Cancer type matched against the curation table's `prefix` column. |
| `--bam` | | | BAM the SVs were called from; enables SAME_START_READS. |
| `--evidence-bam` | | | Write supporting reads to this BAM (needs `--bam`). |
| `--same-start-fraction` | | `0.6` | SAME_START_READS: maximum share at one start. |
| `--min-distinct-reads` | | `3` | SAME_START_READS: minimum distinct starts. |
| `--germline-min-support` | | `40` | Germline: minimum supporting reads for CURATOR. |
| `--target-padding` | | `150` | Bases around targets that count as on target. |
| `--dictionary` | | | Dictionary release directory, with or without partner gene tables. |
| `--build` | | `hg19` | Genome build of the VCF: `hg19` or `hg38`. |
| `--dry-run` | | off | Parse and report counts without writing output. |

<!-- WGS (hidden for now)
| `--targets` | one of | | Capture targets BED (panel data). |
| `--wgs` | one of | off | Whole-genome data: CURATOR uses CGC genes. |
-->

# cnvs

Annotates a Jumble `.cns` segment table for the Curator. Every column and
value of the input is written back unchanged, `gene` included. Only the
`curate` column is filled: it is replaced in place when present and appended as
the last column otherwise.

```bash
# With a Dictionary release: candidate genes per segment
vcf2curator cnvs -i sample.cns -o sample_ann.cns \
    --dictionary /path/to/release --build hg19

# Without: curation table comments for the genes in the gene column
vcf2curator cnvs -i sample.cns -o sample_ann.cns --cancer-type SARC
```

## Input

A tab-separated Jumble `.cns` table with a header row. It needs the columns
`chromosome`, `start`, `end` and `log2`. Coordinates are 1-based and closed,
as Jumble writes them, and `chromosome` may have the `chr` prefix or not.

A missing column, or a row with the wrong number of fields, fails with exit
code `3`.

## The curate column

=== "With `--dictionary`"

    `curate` lists the genes a curator may review on the segment. It is a list
    of candidates, not a call.

    | Segment | Candidates |
    |---|---|
    | log2 above 0 | Genes with an amplification item whose exons the segment overlaps, and amplification regions by name (spaces written as `_`). |
    | log2 below 0 | Genes with a homozygous-deletion or loss-of-function item whose transcript's exons the segment overlaps, and intragenic-deletion items any of whose named exons the segment overlaps, written as `EGFR(ex2-7)`. |
    | log2 equal to 0, or missing | Nothing. |

    Entries are in genomic order and separated by spaces, so the Curator shows
    them as one entry: for example `KRAS`, or `CDKN2A CDKN2B`.

    Arm-level and allelic-imbalance regions are not matched from segments.

    Provisional bounds
    leave the list empty on long segments:

    - longer than 20 Mb with log2 above 0;
    - longer than 10 Mb with log2 below 0.

=== "Without `--dictionary`"

    `curate` lists the curation table's comments (`--curation-ann`) for the
    genes in the segment's `gene` column, matched on `--cancer-type` (default
    `PANCANCER`) and `--vcftype`. This is the same as the pipelines' `annotate_cnvs.py`.

## Options

| Option | Required | Default | Description |
|---|---|---|---|
| `--input`, `-i` | yes | | Jumble `.cns` table. |
| `--output`, `-o` | yes | | Destination table. |
| `--dictionary` | | | Dictionary release directory. |
| `--build` | | `hg19` | Genome build of the segments for `--dictionary`: `hg19` or `hg38`. |
| `--curation-ann` | | bundled | Curation annotation CSV (without `--dictionary`). |
| `--cancer-type` | | `PANCANCER` | Cancer type matched against the curation table's `prefix` column. |
| `--vcftype` | | `somatic` | Segment set type, for curation lookups. |
| `--dry-run` | | off | Parse and report counts without writing output. |

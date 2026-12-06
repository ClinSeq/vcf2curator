# qc

Combines one case's QC metric files into the QC overview table: a header, the
tumor row and, if given, the normal row. The columns are listed under
[Output tables](../reference/output-tables.md#qc-overview).

```bash
vcf2curator qc --output P-0001.qc.tsv \
    --tumor-name  P-0001-T-01 \
    --tumor-hsmetrics  T.hsmetrics.txt --tumor-markdup T.markdup.txt \
    --tumor-insertsize T.insertsize.txt --tumor-contest T.contest.txt \
    --tumor-msings     T.MSI_Analysis.txt \
    --normal-name P-0001-N-01 \
    --normal-hsmetrics  N.hsmetrics.txt --normal-markdup N.markdup.txt \
    --normal-insertsize N.insertsize.txt --normal-contest N.contest.txt
```

## Input files

| Metrics option | Also required | Optional |
|---|---|---|
| `--*-hsmetrics` | `--*-markdup`, `--*-insertsize`, `--*-contest` | `--*-msings` |

`*` is `tumor` or `normal`.

<!-- WGS (hidden for now)
## Panel or whole genome

The design follows the metrics option you give. Tumor and normal must use the
same design.

| Design | Metrics option | Also required | Optional |
|---|---|---|---|
| Panel | `--*-hsmetrics` | `--*-markdup`, `--*-insertsize`, `--*-contest` | `--*-msings` |
| WGS | `--*-wgsmetrics` | `--*-insertsize`, `--*-contest` | |
-->

## Samples

- Sample names come only from `--tumor-name` and `--normal-name`, never from
  file names. They fill the `SAMP` column.
- The normal options are all or nothing. Leave them all out for a tumor-only
  case.

## Values

- Values are copied as they are written in the input files.
- `dedupped_on_bait_rate` is computed as `ON_BAIT_BASES / PF_BASES_ALIGNED`.
- Missing or uncomputed values (Picard `?`, or no mSINGS file) are written as
  `NA`.
- Only the first data row of each Picard file is used.

## All options

| Option | Description |
|---|---|
| `--output`, `-o` | Destination QC table (required). |
| `--tumor-name`, `--normal-name` | Sample names for the `SAMP` column. |
| `--tumor-hsmetrics`, `--normal-hsmetrics` | Picard HsMetrics. |
| `--tumor-markdup`, `--normal-markdup` | Picard MarkDuplicates metrics. |
| `--tumor-insertsize`, `--normal-insertsize` | Picard InsertSize metrics. |
| `--tumor-contest`, `--normal-contest` | ContEst contamination file. |
| `--tumor-msings`, `--normal-msings` | mSINGS `MSI_Analysis.txt`. |
| `--dry-run` | Parse and report without writing output. |

<!-- WGS (hidden for now)
| `--tumor-wgsmetrics`, `--normal-wgsmetrics` | Picard WgsMetrics (WGS). |
-->

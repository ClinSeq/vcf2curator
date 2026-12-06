# Dictionary releases

A Dictionary release is a versioned set of curated variant items: fusions,
structural-variant intervals and flank windows, loss-of-function genes,
small variants, copy-number events and regions. With `--dictionary`,
vcf2curator matches calls against a release instead of the hotspot tables,
the curation table and the Cancer Gene Census.

| Command | What the release is used for |
|---|---|
| [`snvs`](../commands/snvs.md#dictionary-matching) | `HOTSPOT`, `ASSESSMENT` and `CURATE` from small-variant and loss-of-function items. |
| [`svs`](../commands/svs.md#dictionary-placement) | Exon or intron names in `GENE_A`/`GENE_B`, and `CURATE`, `ASSESSMENT` and `CURATOR` from fusion, structural-variant and loss-of-function items. |
| [`cnvs`](../commands/cnvs.md#the-curate-column) | Amplification and homozygous-deletion candidate genes in `curate`. |

Pass `--build hg19` (the default) or `--build hg38` to match the genome build
of your data. The build is not checked against the input.

## Release directory

A release is a directory with:

- `thin_manifest.tsv`, with the columns `file`, `sha256`, `rows` and
  `thin_version`;
- the `dictionary_*.tsv` tables the manifest lists.

Every listed file must exist and match its `sha256`. Otherwise the command
stops with exit code `4`.

### Partner gene tables

[`svs --partner-models`](../commands/svs.md#dictionary-placement) takes a
second directory, used to place breakends in protein-coding genes outside the
release. It has a `MANIFEST.tsv` (columns `kind`, `name`, `sha256`) and gzipped
gene and exon tables for each build, and is checked the same way.

## Provisional thresholds

Dictionary matching itself is complete. These fixed thresholds then hold back
matches that are, on panel data, mostly caller noise. They are screening bounds
for the Curator tables, not part of the Dictionary, and live in
`vcf2curator/dictionary/provisional.py`.

| Threshold | Value | Applies to |
|---|---|---|
| Minimum supporting reads to prefill `ASSESSMENT` | 10 | `svs` |
| No loss-of-function reading from an inversion shorter than | 1 kb | `svs` |
| No loss-of-function reading from a translocation | | `svs` |
| Minimum supporting reads for a flank-window match with any partner | 10 | `svs` |
| No amplification candidates on a segment longer than | 20 Mb | `cnvs` |
| No homozygous-deletion candidates on a segment longer than | 10 Mb | `cnvs` |

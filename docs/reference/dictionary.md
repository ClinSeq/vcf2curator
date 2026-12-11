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

A release can also carry the partner gene tables, which
[`svs`](../commands/svs.md#dictionary-placement) uses to place breakends in
protein-coding genes outside the release's own genes. They sit in the release
directory:

- `MANIFEST.tsv`, with the columns `kind`, `name` and `sha256`: one `file` row
  per table and an optional `version` row;
- `partner_genes_hg19.tsv.gz`, `partner_exons_hg19.tsv.gz`,
  `partner_genes_hg38.tsv.gz` and `partner_exons_hg38.tsv.gz`.

They are read whenever `MANIFEST.tsv` is present, and are checked the same
way. Without them, `svs` places breakends on the release's genes only and logs
one warning.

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

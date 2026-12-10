# igv-snapshots

Takes an IGV snapshot of every variant in a Curator table. It writes an IGV
batch script into `--outdir` and runs IGV on it. IGV loads `--session` and
saves one PNG per variant, named `chr{CHROM}_{START}-{END}.png`, in the same
directory.

```bash
vcf2curator igv-snapshots snvs \
    --input sample.somatic.tsv --session igv_session_snps.xml --outdir snapshots/snvs

vcf2curator igv-snapshots svs \
    --input sample.svs.tsv --session igv_session_sv.xml --outdir snapshots/svs
```

!!! note "Requires IGV"
    IGV must be installed. By default `igv.sh` is run from your `PATH`; use
    `--igv` to point at another launcher. The Docker image includes a headless
    IGV. See [Installation](../getting-started/installation.md#igv-for-snapshots).

## Subcommands

=== "snvs"

    - Batch script: `igv_batch.sh`.
    - Needs the columns `CHROM`, `START`, `END`, `REF` and `ALT`.
    - IGV is centred on `END`. For deletions (first ALT shorter than REF) it
      is centred on `END + round(len(REF) / 2)`.

=== "svs"

    - Batch script: `igv_batch_sv.sh`.
    - Needs the columns `CHROM_A`, `CHROM_B`, `START_A`, `START_B`, `END_A`,
      `END_B` and `CURATOR`.
    - Rows with `CURATOR=NO` are skipped.
    - Each breakpoint is shown as `END ± 150` bp.

## Behaviour

- Columns are read by header name, so column order does not matter.
- `chr` is added to chromosome names that lack it.
- A repeated snapshot name is skipped with a warning.
- A table with no variants writes the batch script but does not start IGV.
- If IGV fails, the command exits with code `6`.

## Options

| Option | Required | Default | Description |
|---|---|---|---|
| `--input`, `-i` | yes | | Curator table (TSV). |
| `--session` | yes | | IGV session XML. |
| `--outdir`, `-o` | yes | | Directory for the batch script and snapshots. |
| `--preferences` | | bundled `igvsnapshot.prefs` | IGV preferences file. |
| `--genome` | | `hg19` | IGV genome ID. |
| `--igv` | | `igv.sh` | IGV launcher. |
| `--port` | | a free port | IGV batch port. |
| `--dry-run` | | off | Log the script and IGV command; write and run nothing. |

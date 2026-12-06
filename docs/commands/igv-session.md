# igv-session

Writes an IGV session file for one sample's results. There are two
subcommands, so the SNV and SV sessions can each use their own BAMs (for
example clipoverlap BAMs for SNVs and nodups BAMs for SVs).

| Subcommand | Writes into `--outdir` |
|---|---|
| `igv-session snvs` | `igv_session_snps.xml` |
| `igv-session svs` | `igv_session_sv.xml` |

```bash
vcf2curator igv-session snvs \
    --outdir results/P-0001/igv \
    --reference-dir /nfs/PROBIO/for_igv --genome hg19 \
    --tumor-bam tumor_clipoverlap.bam --normal-bam normal_clipoverlap.bam \
    --tumor-segments tumor_segments.bedGraph --tumor-bins tumor_bins.bedGraph \
    --somatic-vcf somatic.vep.vcf --germline-vcf germline.vep.vcf \
    --targets capture_targets.bed

vcf2curator igv-session svs \
    --outdir results/P-0001/igv \
    --reference-dir /nfs/PROBIO/for_igv --genome hg19 \
    --tumor-bam tumor_nodups.bam --normal-bam normal_nodups.bam \
    --tumor-evidence-bam tumor.evidence.bam --normal-evidence-bam normal.evidence.bam \
    --tumor-segments tumor_segments.bedGraph --tumor-bins tumor_bins.bedGraph \
    --targets capture_targets.bed
```

## Inputs

Every track input is optional, but at least one is required.

| Option | `snvs` | `svs` |
|---|:---:|:---:|
| `--tumor-bam`, `--normal-bam` | :material-check: | :material-check: |
| `--tumor-evidence-bam`, `--normal-evidence-bam` (GRIDSS) | | :material-check: |
| `--tumor-segments`, `--normal-segments` (CNV bedGraph) | :material-check: | :material-check: |
| `--tumor-bins`, `--normal-bins` (CNV bedGraph) | :material-check: | :material-check: |
| `--germline-afs` (bedGraph) | :material-check: | :material-check: |
| `--somatic-vcf`, `--germline-vcf` | :material-check: | |
| `--targets` (capture BED) | :material-check: | :material-check: |

## Behaviour

- Tracks are ordered tumor before normal, and somatic before germline.
- A missing input file fails the run (exit code `2`). An empty file is skipped
  with a warning.
- A BAM without a `.bai` index next to it logs a warning.
- BAM tracks are coloured by SV type when the file name matches
  `-(N|CFDNA|T)-...(DEL|DUP|INV|TRA).bam`, and grey otherwise.

## Templates and reference tracks

`--genome` (default `hg19`) and `--reference-dir` fill the bundled session
templates in `vcf2curator/resources/igv/`. The reference directory holds the
reference tracks: blacklist, mappability, simple repeats and AR exons.

Use `--template` to supply your own template. It uses the same `{placeholders}`
as the bundled ones.

## Paths

By default, input paths are written as absolute paths. With
`--path-style relative` they are written relative to `--outdir`. IGV resolves
relative paths against the session file's location, so the session keeps
working when the whole results tree is moved. Reference tracks always stay
absolute.

To fix paths in sessions that are already written, use
[`igv-relocate`](igv-relocate.md).

## All options

| Option | Required | Default | Description |
|---|---|---|---|
| `--outdir`, `-o` | yes | | Directory for the session file (created if missing). |
| `--reference-dir` | yes | | Directory with the reference tracks. |
| `--genome` | | `hg19` | IGV genome ID. |
| `--path-style` | | `absolute` | `absolute`, or `relative` to `--outdir`. |
| `--template` | | bundled | Override the session template. |
| `--dry-run` | | off | Check inputs without writing the session. |

Plus the track inputs listed under [Inputs](#inputs).

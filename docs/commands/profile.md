# profile

Writes the YAML profile that the Curator app reads for one case. It lists the
case's metadata and the paths of its output files. Files are referenced, not
embedded.

```bash
vcf2curator profile \
    --case-id P-0001 --tumor-name P-0001-T-01 --normal-name P-0001-N-01 \
    --snvs-somatic P-0001.somatic.tsv --qc P-0001.qc.tsv \
    --svs-somatic P-0001.svs.somatic.tsv --multiqc multiqc_report.html \
    --igv-snapshots-snvs snapshots/snvs --frankenplot-html P-0001.frankenplot.html \
    --output P-0001.profile.yaml
```

## Profile format

Sections and keys with no input are left out.

```yaml
schema_version: 1
case_id: P-0001
project: PROBIO              # --project
cancer_type: prostate        # --cancer-type
samples: {tumor: P-0001-T-01, normal: P-0001-N-01}
variants:
  snvs: {somatic: ..., germline: ...}                 # --snvs-somatic, --snvs-germline
  svs: {somatic: ..., germline: ..., evidence_bam: ...}
qc: {table: ..., multiqc: ...}                        # --qc, --multiqc
igv:
  sessions: {snvs: ..., svs: ...}                     # --igv-session-snvs/-svs
  snapshots: {snvs: ..., svs: ...}                    # --igv-snapshots-snvs/-svs (directories)
cnv: {frankenplot_html: ..., frankenplot_images: [...]}
```

## Validation

The command fails with exit code `3` when:

- a file does not exist or is empty;
- an SNV, SV or QC table does not have the exact Curator header for its slot
  (for example a germline table given as `--snvs-somatic`);
  <!-- WGS (hidden for now): The QC table may be the panel or the WGS layout. -->
- the QC table's `SAMP` column does not contain `--tumor-name` and, if given,
  `--normal-name`.

A snapshot directory without PNGs, or an evidence BAM without a `.bai` index,
only logs a warning.

## Paths

Paths are absolute by default. With `--path-style relative` they are written
relative to the profile's directory. Symlinks are never followed.

## All options

| Option | Required | Description |
|---|---|---|
| `--case-id` | yes | Case identifier. |
| `--tumor-name` | yes | Tumor sample name. |
| `--snvs-somatic` | yes | Somatic SNV Curator table. |
| `--qc` | yes | QC overview table. |
| `--output`, `-o` | yes | Destination YAML profile. |
| `--normal-name` | | Normal sample name (omit if tumor-only). |
| `--project` | | Project name. |
| `--cancer-type` | | Cancer type (free text). |
| `--snvs-germline` | | Germline SNV Curator table. |
| `--svs-somatic`, `--svs-germline` | | SV Curator tables. |
| `--sv-evidence-bam` | | GRIDSS evidence BAM. |
| `--multiqc` | | MultiQC HTML report. |
| `--igv-session-snvs`, `--igv-session-svs` | | IGV session XMLs. |
| `--igv-snapshots-snvs`, `--igv-snapshots-svs` | | Directories of IGV snapshots. |
| `--frankenplot-html` | | Frankenplot HTML report. |
| `--frankenplot-image` | | Frankenplot image (repeatable). |
| `--path-style` | | `absolute` (default) or `relative`. |
| `--dry-run` | | Validate and log the profile without writing it. |

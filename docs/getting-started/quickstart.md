# Quick start

This walk-through processes one tumor/normal panel case, `P-0001`, from
pipeline output to the Curator profile. Replace the file names with your own.

!!! tip "Try before writing"
    Most commands accept `--dry-run`, which parses and checks the inputs and
    reports what would be written, without touching disk.

## 1. Check the VCF

Confirm the VCF is VEP-annotated with the CSQ fields vcf2curator needs:

```bash
vcf2curator validate --input P-0001.somatic.vep.vcf
```

It prints `OK`, or an error naming the missing fields.

## 2. Small variants (SNVs and indels)

```bash
vcf2curator snvs \
    --input  P-0001.somatic.vep.vcf \
    --output P-0001.somatic.tsv \
    --vcftype somatic \
    --tumor-name P-0001-T-01 --normal-name P-0001-N-01

vcf2curator snvs \
    --input  P-0001.germline.vep.vcf \
    --output P-0001.germline.tsv \
    --vcftype germline
```

The hotspot and curation annotation files default to the
[bundled reference set](../reference/reference-files.md).

## 3. Structural variants

```bash
vcf2curator svs \
    --input  P-0001.gridss.vcf \
    --output P-0001.svs.somatic.tsv \
    --vcftype somatic \
    --sdid P-0001-T-01 --cancer-type SARC \
    --targets capture_targets.bed \
    --bam tumor.bam --evidence-bam P-0001.sv.evidence.bam
```

## 4. Copy-number segments

```bash
vcf2curator cnvs \
    --input  P-0001.cns \
    --output P-0001_ann.cns \
    --dictionary /path/to/release --build hg19
```

`--dictionary` also works with [`snvs`](../commands/snvs.md#dictionary-matching)
and [`svs`](../commands/svs.md#dictionary-matching).

## 5. QC table

```bash
vcf2curator qc --output P-0001.qc.tsv \
    --tumor-name P-0001-T-01 \
    --tumor-hsmetrics T.hsmetrics.txt --tumor-markdup T.markdup.txt \
    --tumor-insertsize T.insertsize.txt --tumor-contest T.contest.txt \
    --tumor-msings T.MSI_Analysis.txt \
    --normal-name P-0001-N-01 \
    --normal-hsmetrics N.hsmetrics.txt --normal-markdup N.markdup.txt \
    --normal-insertsize N.insertsize.txt --normal-contest N.contest.txt
```

## 6. IGV sessions and snapshots

```bash
vcf2curator igv-session snvs --outdir igv \
    --genome hg19 \
    --mappability /path/to/igv_reference/wgEncodeCrgMapabilityAlign50mer.bigWig \
    --blacklist /path/to/igv_reference/consensusBlacklist.bed \
    --tumor-bam tumor.bam --normal-bam normal.bam \
    --somatic-vcf P-0001.somatic.vep.vcf --targets capture_targets.bed

vcf2curator igv-snapshots snvs \
    --input P-0001.somatic.tsv \
    --session igv/igv_session_snps.xml \
    --outdir snapshots/snvs
```

## 7. Curator profile

Collect everything into the YAML file the Curator app reads:

```bash
vcf2curator profile \
    --case-id P-0001 --tumor-name P-0001-T-01 --normal-name P-0001-N-01 \
    --snvs-somatic P-0001.somatic.tsv --snvs-germline P-0001.germline.tsv \
    --svs-somatic P-0001.svs.somatic.tsv --sv-evidence-bam P-0001.sv.evidence.bam \
    --qc P-0001.qc.tsv \
    --igv-session-snvs igv/igv_session_snps.xml \
    --igv-snapshots-snvs snapshots/snvs \
    --output P-0001.profile.yaml
```

`profile` checks that every file exists, is not empty, and has the right
Curator header for its slot, so a mix-up such as a germline table passed as
`--snvs-somatic` is caught here.

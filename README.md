<h1 align="center">vcf2curator</h1>

<p align="center">
  <a href="https://github.com/ClinSeq/vcf2curator/actions/workflows/tests.yml">
    <img src="https://github.com/ClinSeq/vcf2curator/actions/workflows/tests.yml/badge.svg" alt="Tests">
  </a>
  <a href="https://clinseq.github.io/vcf2curator/">
    <img src="https://img.shields.io/badge/docs-user%20guide-blue" alt="Documentation">
  </a>
  <a href="https://github.com/ClinSeq/vcf2curator/releases/latest">
    <img src="https://img.shields.io/github/v/release/ClinSeq/vcf2curator" alt="Latest release">
  </a>
</p>

A Python CLI that transforms raw bioinformatics pipeline output (VEP-annotated
VCFs, GRIDSS structural variants, Jumble copy-number segments and QC metrics)
into clean, schema-validated tables ready for ingestion into the **Curator**
web app.

📖 **Documentation: <https://clinseq.github.io/vcf2curator/>**

## Install

Requires Python `>=3.11` and [`uv`](https://docs.astral.sh/uv/).

```bash
uv tool install git+https://github.com/ClinSeq/vcf2curator@v0.1.0
vcf2curator --help
```

See [Installation](https://clinseq.github.io/vcf2curator/getting-started/installation/)
for running from the project environment or with Docker, and the [releases](https://github.com/ClinSeq/vcf2curator/releases)
for what changed.

## Usage

```bash
vcf2curator snvs -i sample.somatic.vep.vcf -o sample.somatic.tsv --vcftype somatic \
    --tumor-name P-0001-T-01 --normal-name P-0001-N-01
```

| Command | Purpose |
|---|---|
| `validate` | Check a VCF is VEP-annotated with the required CSQ fields |
| `snvs` | SNV/indel VCF → Curator table |
| `svs` | GRIDSS SV VCF → Curator table |
| `cnvs` | Jumble segment table → Curator table |
| `qc` | QC metric files → QC overview table |
| `igv-session` | Input files → IGV session XML |
| `igv-relocate` | Rewrite paths in existing IGV sessions |
| `igv-snapshots` | Curator table + IGV session → PNG snapshots |
| `profile` | A case's outputs → Curator YAML profile |

The [Quick start](https://clinseq.github.io/vcf2curator/getting-started/quickstart/)
walks through one case end to end, and the
[Command reference](https://clinseq.github.io/vcf2curator/commands/) lists every
option.

## Development

```bash
uv sync
uv run ruff check . && uv run ruff format --check .
uv run mypy
uv run pytest
uv run --group docs mkdocs serve   # preview the documentation
```

See [Development](https://clinseq.github.io/vcf2curator/development/) for the
project layout and how to add a command.

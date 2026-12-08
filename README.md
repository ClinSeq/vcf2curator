<h1 align="center">vcf2curator</h1>

<p align="center">
  <a href="https://github.com/ClinSeq/vcf2curator/actions/workflows/tests.yml">
    <img src="https://github.com/ClinSeq/vcf2curator/actions/workflows/tests.yml/badge.svg" alt="Tests">
  </a>
</p>

A Python CLI that transforms raw bioinformatics pipeline output into clean,
schema-validated tables ready for ingestion into the **Curator** web app.

It consolidates a set of standalone scripts into one tool with a consistent
interface: a small set of plain subcommands with explicit arguments, a shared
Curator output writer, and consistent logging and error handling.

## Requirements

This project uses [`uv`](https://docs.astral.sh/uv/) exclusively for environment
and dependency management (no `pip`/`conda`/`poetry`). Python `>=3.11`.

```bash
# Install uv (once)
curl -LsSf https://astral.sh/uv/install.sh | sh
```

## Install

### As a standalone CLI (recommended)

Install `vcf2curator` as a real executable on your `PATH`, so it runs like any
other command — no `uv run` prefix:

```bash
# From the project root
uv tool install .

# ...or install editable, so local source edits are picked up without reinstalling
uv tool install --editable .
```

This places the executable at `~/.local/bin/vcf2curator`. Make sure
`~/.local/bin` is on your `PATH` (the uv installer adds it to your shell profile;
open a new shell or `source ~/.profile` if the command isn't found yet):

```bash
vcf2curator --help
```

Update or remove the installed tool later with:

```bash
uv tool install --editable . --reinstall   # refresh after pyproject/deps change
uv tool uninstall vcf2curator              # remove
```

### Run from the project environment (no install)

For a reproducible run pinned to `uv.lock` (e.g. in CI), skip the install and use
`uv run`, which executes inside the project's managed environment:

```bash
uv sync                        # create/sync .venv from uv.lock
uv run vcf2curator --help
```

## Usage

Examples below use the standalone `vcf2curator` command; prefix any of them with
`uv run` to run from the project environment instead.

```bash
# Convert a VEP-annotated somatic VCF into a Curator table
vcf2curator snvs \
    --input  sample.somatic.vep.vcf \
    --output sample.curator.tsv \
    --vcftype somatic \
    --tumor-name P-0001-T-01 --normal-name P-0001-N-01
# --hotspot-snv/--hotspot-indel/--curation-ann default to the bundled files

# Germline call set, whole-genome filters
vcf2curator snvs -i sample.germline.vep.vcf -o out.tsv \
    --vcftype germline --wgs

# Convert a GRIDSS SV VCF into a Curator table (panel data), with an evidence BAM
vcf2curator svs \
    --input  sample.gridss.vcf \
    --output sample.sv.curator.tsv \
    --vcftype somatic \
    --sdid P-0001-T-01 --cancer-type PROJ \
    --targets capture_targets.bed \
    --bam tumor.bam --evidence-bam sample.sv.evidence.bam

# IGV session files for one sample: SNV session and SV session, each with its own BAMs
vcf2curator igv-session snvs \
    --outdir results/P-0001/igv \
    --genome hg19 \
    --ar-exons /nfs/PROBIO/for_igv/AR_exon_genomic_locations.bed \
    --mappability /nfs/PROBIO/for_igv/wgEncodeCrgMapabilityAlign50mer.bigWig \
    --blacklist /nfs/PROBIO/for_igv/consensusBlacklist.bed \
    --simple-repeats /nfs/PROBIO/for_igv/simple_repeats.bed \
    --tumor-bam tumor_clipoverlap.bam --normal-bam normal_clipoverlap.bam \
    --tumor-segments tumor_segments.bedGraph --tumor-bins tumor_bins.bedGraph \
    --somatic-vcf somatic.vep.vcf --germline-vcf germline.vep.vcf \
    --targets capture_targets.bed
vcf2curator igv-session svs \
    --outdir results/P-0001/igv \
    --genome hg19 \
    --ar-exons /nfs/PROBIO/for_igv/AR_exon_genomic_locations.bed \
    --mappability /nfs/PROBIO/for_igv/wgEncodeCrgMapabilityAlign50mer.bigWig \
    --blacklist /nfs/PROBIO/for_igv/consensusBlacklist.bed \
    --simple-repeats /nfs/PROBIO/for_igv/simple_repeats.bed \
    --tumor-bam tumor_nodups.bam --normal-bam normal_nodups.bam \
    --tumor-evidence-bam tumor.evidence.bam --normal-evidence-bam normal.evidence.bam \
    --tumor-segments tumor_segments.bedGraph --tumor-bins tumor_bins.bedGraph \
    --targets capture_targets.bed

# Rewrite paths in existing sessions after moving results to another server
vcf2curator igv-relocate results/P-0001/igv/*.xml \
    --replace /old/server/results=/new/server/results

# Combine one case's QC metrics (tumor + normal, panel) into a QC table
vcf2curator qc -o P-0001.qc.txt \
    --tumor-name  P-0001-T-01 \
    --tumor-hsmetrics  T.picard-hsmetrics.txt --tumor-markdup  T.picard-markdup.metrics.txt \
    --tumor-insertsize T.picard-insertsize.txt --tumor-contest T.contest.txt \
    --tumor-msings     T.MSI_Analysis.txt \
    --normal-name P-0001-N-01 \
    --normal-hsmetrics  N.picard-hsmetrics.txt --normal-markdup N.picard-markdup.metrics.txt \
    --normal-insertsize N.picard-insertsize.txt --normal-contest N.contest.txt

# Snapshot the variants of a Curator table in IGV (needs igv.sh on PATH, or --igv)
vcf2curator igv-snapshots snvs -i sample.somatic.tsv --session igv_session_snps.xml -o snapshots/snvs
vcf2curator igv-snapshots svs  -i sample.svs.tsv     --session igv_session_sv.xml   -o snapshots/svs

# Collect one case's outputs into a Curator profile (YAML)
vcf2curator profile --case-id P-0001 --tumor-name P-0001-T-01 --normal-name P-0001-N-01 \
    --snvs-somatic P-0001.somatic.tsv --qc P-0001.qc.tsv \
    --svs-somatic P-0001.svs.somatic.tsv --multiqc multiqc_report.html \
    --igv-snapshots-snvs snapshots/snvs --frankenplot-html P-0001.frankenplot.html \
    -o P-0001.profile.yaml

# Check a VCF is VEP-annotated with the required CSQ fields, without writing output
vcf2curator validate --input sample.vep.vcf

# See what would be written without touching disk
vcf2curator snvs ... --dry-run
```

Global flags: `--verbose/-v`, `--quiet/-q`. Distinct exit codes are used for
failure modes (input validation `3`, missing annotation resource `4`, schema
error `5`, IGV run failure `6`).

### `snvs` — SNV/indel VCF → Curator table

Reads a VEP-annotated somatic or germline VCF and emits the Curator table.
Annotation resources (`--hotspot-snv`, `--hotspot-indel`, `--curation-ann`)
default to the bundled reference set; pass a path to override. `--cgc` is optional.
See [Bundled reference files](#bundled-reference-files).

- No `OncoKB` or `NUM_TOOLS` columns; `ASSESSMENT` is the last column.
- `CURATE` (without `--dictionary`) comes from `--curation-ann`, matched on
  `--cancer-type` (default `PANCANCER`) and `--vcftype`. It is never taken from
  the input file name.
- `RSID` keeps only dbSNP `rs` identifiers.
- **Dictionary** (optional): `--dictionary` (a Dictionary release directory) and
  `--build` (`hg19` default). Every record is matched to the release's small-variant
  and loss-of-function items; the hotspot tables, the curation table, `--cgc` and the
  built-in non-coding hotspot loci are then not read.
  - `HOTSPOT`: `Hotspot` for an exact match (protein change, nucleotide allele),
    `Warmspot` for a rule match (residue, codon range, splice window, exon with
    consequence, consequence class); never from a loss-of-function item or a
    pharmacogenomic gene.
  - `ASSESSMENT`: `HOTSPOT` when `HOTSPOT` is set, else `HIGH` when a
    loss-of-function item matched, else empty.
  - `CURATE`: `<gene> <label>` per matched item and `<gene> loss of function`,
    joined by `,`.
  - `CGC_ANN` is empty. A somatic record is kept when the filters below keep it or
    any item matched; whole-genome germline needs a release gene instead of a
    Cancer Gene Census gene.
- Unused FORMAT/INFO header definitions are relaxed in memory to
  `Number=.,Type=String`; the file is not modified.
- Never relaxed: FORMAT `GT`, `DP`, `AD`, `AF`, `VAF`, `DP4`; INFO `CSQ`.
- A mistyped field that is read fails with `InputValidationError`.

Tumor/normal samples are never inferred from sample names. Somatic VCFs require
`--tumor-name` and `--normal-name`, which must match VCF header sample names.
For germline VCFs both are optional: if given they are used as-is (`--tumor-name`
needs `--normal-name`), otherwise the first sample is the normal and an optional
second sample is the tumor (used for T_VAF).

Filtering thresholds are configurable and default to the legacy behaviour:

| Flag | Default | Effect |
|---|---|---|
| `--impact` (repeatable) | `HIGH`, `MODERATE` | IMPACT values treated as actionable |
| `--keep-filter` (repeatable) | somatic `PASS`,`LowQual` / germline `PASS` | FILTER values kept |
| `--include-splice / --no-include-splice` | on | keep splice-region variants |
| `--include-hotspot / --no-include-hotspot` | on | keep hotspot variants (somatic) |
| `--wgs` | off | apply whole-genome filters |
| `--wgs-min-alt` | `5` | min tumor ALT reads (somatic WGS) |

### Bundled reference files

Defaults for the annotation options. Each file is versioned by its file name.

| Option | Commands | Bundled file |
|---|---|---|
| `--hotspot-snv` | `snvs` | `cancer_hotspot_v2_snv.csv` |
| `--hotspot-indel` | `snvs` | `cancer_hotspot_v2_indel.csv` |
| `--curation-ann` | `snvs`, `svs` | `curation_table_v4_20260227.csv` |
| `--genes` | `svs` | `human_grch37_87.bed` |
| `--exons` | `svs` | `Homo_sapiens.GRCh37.87.exons-only.merged.bed` |

Files live in `vcf2curator/resources/reference/`. To update a file: add the new
version there and point its entry in `_FILES`
(`vcf2curator/resources/reference/__init__.py`) at it.

`--targets` is not bundled; pass the capture BED per run.

The exons BED is built from `Homo_sapiens.GRCh37.87.exons-only.gtf` (merged
intervals; same overlap results as the GTF):

```bash
python scripts/gtf_to_exons_bed.py Homo_sapiens.GRCh37.87.exons-only.gtf \
    vcf2curator/resources/reference/Homo_sapiens.GRCh37.87.exons-only.merged.bed
```

### `svs` — GRIDSS structural variant VCF → Curator table

Reads a GRIDSS VCF and writes one row per event; a translocation (TRA) gets one
row per breakend. Only PASS records are used. Single breakends and events
touching a contig outside 1–22/X/Y (with or without `chr`) are skipped.

- **SV type** (DEL/DUP/INS/INV/TRA) is derived from each record's breakend ALT,
  using the same rules as StructuralVariantAnnotation's `simpleEventType`, so no
  R step is needed.
- **TOOL** is `gridss`.
- **Dictionary** (optional): `--dictionary` (a Dictionary release directory) names
  the exon or intron of each gene holding a breakend in GENE_A/GENE_B, e.g.
  `GENEA int3`; several genes are joined by `/`. A release that carries the
  partner gene tables also places breakends in protein-coding genes outside its
  own genes. `--build` (`hg19` default, `hg38`) selects the build. A breakend in no
  such gene keeps the `--genes` name. The release is checked against its
  manifests. With `--dictionary`, each event is also matched to the release's
  fusion, structural-variant and loss-of-function items:
  - CURATE lists the readings, e.g.
    `GENEC::GENEA fusion [in_frame; verified],GENEB activation` (fusions 5'::3',
    with the frame and whether the breakend orientations confirm the direction);
    the curation table is not used.
  - Provisional thresholds (`vcf2curator/dictionary/provisional.py`) withhold
    matches that are mostly caller noise: no INACTIVATION from a translocation or
    from an inversion shorter than 1 kb, and no flank-window match with any partner
    below 10 supporting reads.
  - ASSESSMENT (the last column, empty without `--dictionary`) is prefilled with
    FUSION, ACTIVATION or INACTIVATION, in that order of precedence, on events
    with CURATOR=YES and at least 10 supporting reads. Germline events never read
    as a fusion.
  - CGC_ANN is empty; CURATOR is YES when a breakend lies in a release gene and,
    with `--targets`, a breakend lies within `--target-padding` bp of a target (then
    the germline and exon steps as below).
- **Annotations:** `--genes` (BED with gene symbol in column 4) gives
  GENE_A/GENE_B, `--cgc` gives CGC_ANN, `--curation-ann` gives CURATE (matched
  on `--cancer-type`, default `PANCANCER`, and `--vcftype`). `--exons` is a BED file. `--genes` and `--exons`
  default to the bundled files.
- **CURATOR:** with `--targets` (panel BED), an event is YES when a breakend is
  within `--target-padding` bp of a target; with `--wgs`, when either gene is in
  CGC. Germline events below `--germline-min-support` reads, and non-TRA events
  that overlap no exon, are set to NO. Give exactly one of `--targets`/`--wgs`.
- **`--bam`** (optional) drops events whose supporting reads (INFO/BPNAMES) all
  start at the same place (SAME_START_READS). Add `--evidence-bam` to also write
  those reads to a sorted, indexed BAM for IGV review.

| Flag | Default | Effect |
|---|---|---|
| `--target-padding` | `150` | bp around a target that still counts as on target |
| `--germline-min-support` | `40` | germline: min supporting reads for CURATOR=YES |
| `--same-start-fraction` | `0.6` | SAME_START_READS: max share of reads at one position |
| `--min-distinct-reads` | `3` | SAME_START_READS: min distinct read positions |

### `cnvs` — Jumble segment table → Curator table

```bash
vcf2curator cnvs -i sample.cns -o sample_ann.cns --dictionary /path/to/release --build hg19
```

- Every column and value of the `.cns` is written back unchanged, `gene` included;
  only `curate` is filled (replaced in place when present, appended last otherwise).
  The table needs `chromosome`, `start`, `end` and `log2`.
- Without `--dictionary`, `curate` lists `--curation-ann` comments for the genes in
  the `gene` column, matched on `--cancer-type` (default `PANCANCER`) and `--vcftype`.
- With `--dictionary`, `curate` lists the genes a curator may review on the segment;
  it is not a call. Above log2 0, the amplification candidates: genes with an
  amplification item whose exons the segment overlaps, and amplification regions by
  name (spaces as `_`). Below log2 0, the homozygous-deletion candidates: genes with a
  homozygous-deletion or
  loss-of-function item whose transcript's exons the segment overlaps, and
  intragenic-deletion items any of whose named exons it overlaps, as `EGFR(ex2-7)`.
  Entries are in genomic order, separated by spaces, e.g. `KRAS`, `CDKN2A CDKN2B`.
  Provisional bounds (`vcf2curator/dictionary/provisional.py`):
  no list on a segment longer than 20 Mb (log2 above 0) or 10 Mb (below 0).

### `igv-session` — input files → IGV session XML

Two subcommands, each writing one session into `--outdir` (created if missing):
`igv-session snvs` writes `igv_session_snps.xml`, `igv-session svs` writes
`igv_session_sv.xml`. Each takes its own BAMs, so the SNV session can use
clipoverlap BAMs and the SV session nodups BAMs. Every input is optional, but at
least one is required.

| Option | `snvs` | `svs` |
|---|---|---|
| `--tumor-bam`, `--normal-bam` | yes | yes |
| `--tumor-evidence-bam`, `--normal-evidence-bam` (GRIDSS) | no | yes |
| `--tumor-/--normal-segments`, `--tumor-/--normal-bins`, `--germline-afs` (bedGraph) | yes | yes |
| `--somatic-vcf`, `--germline-vcf` | yes | no |
| `--targets` (capture BED) | yes | yes |
| `--ar-exons`, `--mappability`, `--blacklist`, `--simple-repeats` (reference tracks) | yes | yes |

- Tracks are ordered tumor before normal and somatic before germline.
- Missing files fail (exit 2). Empty files are skipped with a warning.
- A warning is logged for a BAM without a `.bai` index next to it.
- Reference tracks: `--ar-exons` (BED), `--mappability` (bigWig), `--blacklist`
  (BED) and `--simple-repeats` (BED). Each is optional; an omitted file leaves its
  track out. They need not exist on the host that writes the session (a warning is
  logged), are always written as absolute paths, and do not count as inputs.
- `--genome` (default `hg19`) and the reference tracks fill the bundled templates in
  `vcf2curator/resources/igv/`. Override with `--template`; custom templates use
  the same `{placeholders}` (`{mappability_track}`, `{ar_exons_track}`,
  `{blacklist_track}`, `{simple_repeats_track}`; `{reference_dir}` is gone).
- BAM tracks are coloured by SV type when the file name matches
  `-(N|CFDNA|T)-...(DEL|DUP|INV|TRA).bam`; grey otherwise.

**Moving results between servers**

- `--path-style relative` writes input paths relative to `--outdir`. IGV resolves
  them against the session file's location, so sessions keep working when the
  results tree is moved as a whole. Reference tracks stay absolute.
- `igv-relocate SESSION.xml... --replace OLD=NEW` (repeatable) rewrites path
  prefixes in `Resource/@path` and `Track/@id` of existing sessions, in place.
  A prefix matches a whole path or a leading directory; the first match wins.
  Use `--dry-run` to see how many paths would change.

### `qc` — QC metric files → QC overview table

Combines one case's QC files into a tab-separated table: a header, the tumor
row and, if given, the normal row. Each sample gets its own `--tumor-*` /
`--normal-*` options. Sample names come only from `--tumor-name` /
`--normal-name`, never from file names. Normal options are all-or-nothing;
leave them out for tumor-only cases.

| Design | Metrics option | Also required | Optional | Output columns |
|---|---|---|---|---|
| Panel | `--*-hsmetrics` | `--*-markdup`, `--*-insertsize`, `--*-contest` | `--*-msings` | SAMP, MEAN_TARGET_COVERAGE, FOLD_ENRICHMENT, dedupped_on_bait_rate, FOLD_80_BASE_PENALTY, READ_PAIRS_EXAMINED, PERCENT_DUPLICATION, contamination_%, MEDIAN_INSERT_SIZE, msing_score |
| WGS | `--*-wgsmetrics` | `--*-insertsize`, `--*-contest` | — | SAMP, MEAN_COVERAGE, FOLD_80_BASE_PENALTY, contamination_%, MEDIAN_INSERT_SIZE |

The design follows the metrics option given, and tumor and normal must use the
same one. Values are copied as written in the input files;
`dedupped_on_bait_rate` is `ON_BAIT_BASES / PF_BASES_ALIGNED`. Missing or
uncomputed values (Picard `?`, no mSINGS file) are written as `NA`. Only the
first data row of each Picard file is used.

### `igv-snapshots snvs|svs` — Curator table + IGV session → PNG snapshots

Writes an IGV batch script (`igv_batch.sh` / `igv_batch_sv.sh`) into
`--outdir` and runs IGV on it. IGV loads `--session` and saves one PNG per
variant, named `chr{CHROM}_{START}-{END}.png`, into the same directory.
Columns are read by header name. `chr` is added to chromosomes that lack it.
A repeated snapshot name is skipped with a warning.

- **`snvs`** (needs CHROM, START, END, REF, ALT): IGV is centred on END. For
  deletions (first ALT shorter than REF) it is centred at
  `END + round(len(REF) / 2)`.
- **`svs`** (needs CHROM_A/B, START_A/B, END_A/B, CURATOR): rows with
  CURATOR=NO are skipped. Each breakpoint is shown as `END ± 150` bp.

| Flag | Default | Effect |
|---|---|---|
| `--preferences` | bundled `igvsnapshot.prefs` | IGV preferences file |
| `--genome` | `hg19` | IGV genome ID |
| `--igv` | `igv.sh` | IGV launcher |
| `--port` | a free port | IGV batch port |
| `--dry-run` | off | log the script and IGV command; write and run nothing |

A table with no variants writes the script but does not start IGV.

### `profile` — case outputs → Curator YAML profile

Writes one YAML file listing a case's metadata and the paths of its outputs.
This is the file the Curator app reads. Files are referenced, not embedded.
Sections and keys with no input are left out.

```yaml
schema_version: 1
case_id: P-0001
project: PROBIO              # --project (optional)
cancer_type: prostate        # --cancer-type (optional)
samples: {tumor: P-0001-T-01, normal: P-0001-N-01}
variants:
  snvs: {somatic: ..., germline: ...}                 # --snvs-somatic, --snvs-germline
  svs: {somatic: ..., germline: ..., evidence_bam: ...}
qc: {table: ..., multiqc: ...}                        # --qc, --multiqc
igv:
  sessions: {snvs: ..., svs: ...}                     # --igv-session-snvs/-svs
  snapshots: {snvs: ..., svs: ...}                    # --igv-snapshots-snvs/-svs (directories)
cnv: {frankenplot_html: ..., frankenplot_images: [...]}  # --frankenplot-image is repeatable
```

Required: `--case-id`, `--tumor-name`, `--snvs-somatic`, `--qc`, `--output`.
Paths are absolute by default. `--path-style relative` writes them relative
to the profile's directory. Symlinks are never followed.

Validation (exit `3` on failure):
- Every file must exist and must not be empty.
- The SNV, SV and QC tables must have the exact Curator header for their slot
  (e.g. a germline table given as `--snvs-somatic` fails). The QC table may
  be panel or WGS.
- The QC table's SAMP column must contain `--tumor-name` and, if given,
  `--normal-name`.
- A snapshot directory without PNGs, or an evidence BAM without a `.bai`, only
  logs a warning.

## Development

Run these before committing:

```bash
uv run ruff check .
uv run ruff format --check .
uv run mypy
uv run pytest
```

## Project layout

```
vcf2curator/
├── cli.py               # builds the Typer app, registers commands
├── commands/            # one module per subcommand (snvs.py, svs.py, qc.py, profile.py, igv_session.py, igv_relocate.py, igv_snapshots.py, validate.py, _shared.py)
├── utils/               # shared helpers (gridss.py, evidence.py, picard.py)
├── curator/             # schema.py + shared, schema-validated writer.py
├── resources/igv/       # bundled IGV files (session templates, igvsnapshot.prefs)
├── resources/reference/ # bundled annotation reference files
├── annotations/         # CGC / hotspot / curation loaders, BED intervals
├── logging_config.py
└── exceptions.py
tests/                   # pytest suite + small synthetic fixtures/
```

Adding a new command = add `commands/<name>.py` holding the Typer function and
its logic (using the shared `CuratorWriter` for output and `commands/_shared.py`
for `--verbose/--quiet` and exit codes), then register it in `cli.py` with
`app.command()(<name>)`.


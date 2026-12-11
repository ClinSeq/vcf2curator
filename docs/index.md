---
hide:
  - navigation
---

# vcf2curator

**vcf2curator** is a command-line tool that turns raw bioinformatics pipeline
output (VEP-annotated VCFs, GRIDSS structural variant calls, Jumble copy-number
segments and QC metrics) into clean, schema-validated tables ready for the
**Curator** web app. Calls can be matched against a
Dictionary release of curated variant items.

It replaces a set of standalone scripts with one tool that has the same
interface everywhere: plain subcommands with explicit arguments, one shared
Curator output writer, and consistent logging, validation and exit codes.

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } __Install__

    ---

    Install the CLI with `uv`, or run the Docker image in a pipeline.

    [:octicons-arrow-right-24: Installation](getting-started/installation.md)

-   :material-rocket-launch:{ .lg .middle } __Quick start__

    ---

    Go from pipeline output to a Curator profile for one case.

    [:octicons-arrow-right-24: Quick start](getting-started/quickstart.md)

-   :material-console:{ .lg .middle } __Commands__

    ---

    What each subcommand reads, writes and checks, with every option.

    [:octicons-arrow-right-24: Command reference](commands/index.md)

-   :material-table:{ .lg .middle } __Output tables__

    ---

    The exact columns of every table the Curator reads.

    [:octicons-arrow-right-24: Output tables](reference/output-tables.md)

</div>

## How it fits together

Each command handles one kind of pipeline output. `profile` then collects the
results of one case into the YAML file that the Curator app loads.

```mermaid
flowchart LR
    vcf[VEP-annotated VCF] --> snvs
    gridss[GRIDSS SV VCF] --> svs
    cns[Jumble .cns] --> cnvs
    metrics[Picard / ContEst / mSINGS] --> qc
    bams[BAMs, bedGraphs, VCFs] --> session[igv-session]
    dict{{Dictionary release}} -.-> snvs
    dict -.-> svs
    dict -.-> cnvs

    snvs --> snvtab[(SNV table)]
    svs --> svtab[(SV table)]
    cnvs --> cnvtab[(CNV segment table)]
    qc --> qctab[(QC table)]
    session --> xml[(IGV session XML)]

    snvtab --> snap[igv-snapshots]
    svtab --> snap
    xml --> snap
    snap --> png[(PNG snapshots)]

    snvtab --> profile
    svtab --> profile
    qctab --> profile
    xml --> profile
    png --> profile
    profile --> yaml[(Curator profile YAML)]
```

## Design principles

- **Explicit inputs.** Sample names are never guessed from file names or VCF
  sample order where it matters; you pass them on the command line.
- **Fixed output contract.** Column names and order match what the Curator
  expects. See [Output tables](reference/output-tables.md).
- **Fail loudly.** Bad input stops the run with a clear message and a distinct
  [exit code](reference/exit-codes.md), not a half-written table.
- **Safe to try.** Commands that write files support `--dry-run`.

# Installation

vcf2curator needs **Python 3.11 or newer** and uses
[`uv`](https://docs.astral.sh/uv/) for installation and environment
management.

```bash
# Install uv (once)
curl -LsSf https://astral.sh/uv/install.sh | sh
```

## Install the CLI

=== "Standalone command (recommended)"

    Installs `vcf2curator` as an executable on your `PATH`, so it runs like any
    other command:

    ```bash
    git clone https://github.com/ClinSeq/vcf2curator.git
    cd vcf2curator
    uv tool install .
    ```

    The executable goes to `~/.local/bin/vcf2curator`. If the command is not
    found, make sure `~/.local/bin` is on your `PATH`. The uv installer adds it
    to your shell profile, so open a new shell or run `source ~/.profile`.

    To update or remove it later:

    ```bash
    uv tool install . --reinstall   # after pulling a new version
    uv tool uninstall vcf2curator
    ```

=== "Project environment (no install)"

    For a run pinned to the exact versions in `uv.lock` (for example in CI),
    skip the install and use `uv run`:

    ```bash
    uv sync
    uv run vcf2curator --help
    ```

    Prefix any command in this guide with `uv run` to use this mode.

=== "Docker"

    The repository's `Dockerfile` builds an image with vcf2curator and a
    headless IGV (for [`igv-snapshots`](../commands/igv-snapshots.md)):

    ```bash
    docker build -t vcf2curator .
    docker run --rm -v "$PWD:/data" -w /data vcf2curator \
        vcf2curator snvs -i sample.vep.vcf -o sample.tsv --vcftype germline
    ```

    The image has no `ENTRYPOINT`, so workflow managers such as Nextflow can
    run their own commands in it. It includes `procps` for Nextflow task
    metrics.

## Check the installation

```bash
vcf2curator --version
vcf2curator --help
```

## IGV for snapshots

Only [`igv-snapshots`](../commands/igv-snapshots.md) needs IGV. It runs
`igv.sh` from your `PATH` by default; pass `--igv /path/to/igv.sh` to use
another launcher. On a machine without a display, run IGV under `xvfb-run`
or use the Docker image, which already does this.

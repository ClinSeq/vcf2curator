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

    Installs a [released version](https://github.com/ClinSeq/vcf2curator/releases)
    of `vcf2curator` as an executable on your `PATH`, so it runs like any other
    command:

    ```bash
    uv tool install git+https://github.com/ClinSeq/vcf2curator@v0.1.0
    ```

    Replace `v0.1.0` with the release you want. The executable goes to
    `~/.local/bin/vcf2curator`. If the command is not found, make sure
    `~/.local/bin` is on your `PATH`. The uv installer adds it to your shell
    profile, so open a new shell or run `source ~/.profile`.

    To change version or remove it later:

    ```bash
    uv tool install git+https://github.com/ClinSeq/vcf2curator@v0.2.0 --reinstall
    uv tool uninstall vcf2curator
    ```

    To install from a local clone instead, run `uv tool install .` in it.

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
    headless IGV (for [`igv-snapshots`](../commands/igv-snapshots.md)). Build
    it from a release tag so the image matches a released version:

    ```bash
    git clone --branch v0.1.0 https://github.com/ClinSeq/vcf2curator.git
    cd vcf2curator
    docker build -t vcf2curator:0.1.0 .
    docker run --rm -v "$PWD:/data" -w /data vcf2curator:0.1.0 \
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

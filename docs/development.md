# Development

vcf2curator uses `uv` for everything: dependencies, the environment and
running tools. Do not use `pip`, `conda` or `poetry` in this project.

## Set up

```bash
git clone https://github.com/ClinSeq/vcf2curator.git
cd vcf2curator
uv sync
```

## Checks

Run these before committing:

```bash
uv run ruff check .
uv run ruff format --check .
uv run mypy
uv run pytest
```

## Documentation

This site is built with [MkDocs](https://www.mkdocs.org/) and the
[Material](https://squidfunk.github.io/mkdocs-material/) theme. The pages live
in `docs/` and the navigation in `mkdocs.yml`.

```bash
uv run --group docs mkdocs serve           # live preview at http://127.0.0.1:8000
uv run --group docs mkdocs build --strict  # build into site/, failing on warnings
```

The site is published to GitHub Pages by the `docs` workflow on every push to
`main`.

## Branches and releases

Feature branches are merged into `dev`. A release is a pull request from
`dev` into `main`:

1. On `dev`, bump the version in `pyproject.toml`, which is its only source:

    ```bash
    uv version --bump patch   # or minor / major; also updates uv.lock
    ```

2. Open a pull request from `dev` into `main`. The `Version check` workflow
   fails if that version is already released.
3. Merge it. The `Release` workflow then runs the tests and creates the
   `v<version>` tag and a GitHub Release with the wheel, the sdist and notes
   generated from the merged pull requests. The `docs` workflow publishes
   this site.

A push to `main` whose version is already tagged releases nothing, and a
failed release can be re-run from the Actions tab.

## Project layout

```text
vcf2curator/
├── cli.py               # builds the Typer app and registers commands
├── commands/            # one module per subcommand
├── dictionary/          # Dictionary release reading, placement and matching
├── curator/             # schema.py and the shared, schema-validated writer
├── annotations/         # CGC, hotspot and curation loaders, BED intervals
├── utils/               # shared helpers (GRIDSS, evidence BAM, Picard)
├── resources/igv/       # bundled IGV session templates and preferences
├── resources/reference/ # bundled annotation reference files
├── logging_config.py
└── exceptions.py
tests/                   # pytest suite with small synthetic fixtures
docs/                    # this documentation
```

## Adding a command

1. Add `vcf2curator/commands/<name>.py` with the Typer function and its logic.
   Use the shared `CuratorWriter` for output, and `commands/_shared.py` for
   `--verbose`/`--quiet` and exit codes.
2. Register it in `cli.py` with `app.command()(<name>)`.
3. Add tests under `tests/test_commands/test_<name>.py`.
4. Add a page under `docs/commands/` and list it in `mkdocs.yml`.

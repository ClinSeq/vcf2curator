# Commands

| Command | Reads | Writes |
|---|---|---|
| [`validate`](validate.md) | VEP-annotated VCF | Nothing; checks the VCF only |
| [`snvs`](snvs.md) | VEP-annotated somatic or germline VCF | SNV/indel Curator table |
| [`svs`](svs.md) | GRIDSS structural variant VCF | SV Curator table, optional evidence BAM |
| [`cnvs`](cnvs.md) | Jumble `.cns` segment table | The same table with `curate` filled |
| [`qc`](qc.md) | Picard, ContEst and mSINGS metric files | QC overview table |
| [`igv-session`](igv-session.md) | BAMs, bedGraphs, VCFs, capture BED | IGV session XML (SNV or SV) |
| [`igv-relocate`](igv-relocate.md) | Existing IGV session XMLs | The same files, with paths rewritten |
| [`igv-snapshots`](igv-snapshots.md) | Curator table and IGV session | One PNG per variant |
| [`profile`](profile.md) | All of a case's outputs | Curator profile YAML |

## Options every command has

| Option | Effect |
|---|---|
| `--verbose`, `-v` | Debug logging. |
| `--quiet`, `-q` | Log errors only. |
| `--help` | Show the command's options and exit. |

Commands that write files also take `--dry-run`, which checks the inputs and
logs what would be written without writing anything.

Run `vcf2curator --version` to print the installed version.

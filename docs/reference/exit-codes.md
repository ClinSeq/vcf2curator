# Exit codes and logging

## Exit codes

Each kind of failure has its own exit code, so scripts and workflow managers
can tell them apart.

| Code | Meaning | Typical cause |
|---|---|---|
| `0` | Success | |
| `1` | Other error | An unexpected failure. |
| `2` | Usage error | A missing required option, an unknown option, or an input file that does not exist. |
| `3` | Input validation error | A malformed VCF or table, a missing CSQ field, wrong sample names, or a wrong table header in `profile`. |
| `4` | Missing annotation resource | An annotation file that cannot be found or read. |
| `5` | Schema error | An output row that does not match the Curator schema. |
| `6` | IGV run failure | IGV failed during `igv-snapshots`. |

For codes `3` to `6`, the error message is logged before the command exits.

## Logging

Logs go to standard error.

| Option | Level |
|---|---|
| (default) | Information, warnings and errors. |
| `--verbose`, `-v` | Debug messages as well. |
| `--quiet`, `-q` | Errors only. Takes precedence over `--verbose`. |

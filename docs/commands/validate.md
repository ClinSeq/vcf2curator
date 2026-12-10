# validate

Checks that a VCF is readable and VEP-annotated with the CSQ fields that
[`snvs`](snvs.md) needs. It writes nothing and needs no annotation files, so it
is a quick check to run before a conversion.

```bash
vcf2curator validate --input sample.vep.vcf
```

On success it prints `OK` and exits `0`. Otherwise it logs the problem and exits
`3` (see [Exit codes](../reference/exit-codes.md)).

## What is checked

- The file opens as a VCF (plain or bgzipped, no index needed).
- The header declares an `INFO/CSQ` field with a field description.
- The CSQ description includes all of these fields:
  `SYMBOL`, `Gene`, `IMPACT`, `Consequence`, `Feature`, `HGVSc`, `HGVSp`,
  `CLIN_SIG`, `BrcaEx_ClinicalSignificance`.

## Options

| Option | Required | Description |
|---|---|---|
| `--input`, `-i` | yes | VEP-annotated VCF to check. |

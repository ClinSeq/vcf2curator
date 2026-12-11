# Bundled reference files

These files are the defaults for the annotation options. Pass a path to any of
the options to use a different file.

| Option | Used by | Bundled file |
|---|---|---|
| `--hotspot-snv` | `snvs` | `cancer_hotspot_v2_snv.csv` |
| `--hotspot-indel` | `snvs` | `cancer_hotspot_v2_indel.csv` |
| `--curation-ann` | `snvs`, `svs`, `cnvs` | `curation_table_v4_20260227.csv` |
| `--genes` | `svs` | `human_grch37_87.bed` |
| `--exons` | `svs` | `Homo_sapiens.GRCh37.87.exons-only.merged.bed` |

Not bundled, so pass them per run:

- `--cgc`, the Cancer Gene Census TSV (`snvs`, `svs`);
- `--targets`, the capture BED (`svs`, `igv-session`);
- `--dictionary` (`snvs`, `svs`, `cnvs`), a Dictionary release directory, which
  can also carry the partner gene tables for `svs`.

With `--dictionary`, `snvs` does not read the hotspot tables or the curation
table, and `svs` and `cnvs` do not read the curation table.

## Updating a file

The files live in `vcf2curator/resources/reference/`, and each one is versioned
by its file name.

1. Add the new version to `vcf2curator/resources/reference/`.
2. Point its entry in `_FILES` in
   `vcf2curator/resources/reference/__init__.py` at the new file.

## Rebuilding the exons BED

The exons BED is built from `Homo_sapiens.GRCh37.87.exons-only.gtf` as merged
intervals, which give the same overlap results as the GTF:

```bash
python scripts/gtf_to_exons_bed.py Homo_sapiens.GRCh37.87.exons-only.gtf \
    vcf2curator/resources/reference/Homo_sapiens.GRCh37.87.exons-only.merged.bed
```

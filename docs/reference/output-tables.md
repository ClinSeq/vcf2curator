# Output tables

All tables are tab-separated with one header row. Column names and order are
the Curator's input contract: they match the headers of the legacy scripts and
must not change without a matching change in the Curator.
[`profile`](../commands/profile.md) checks that each table it is given has
exactly these headers.

The column lists are defined in `vcf2curator/curator/schema.py`.

!!! warning "Tables from earlier versions"
    The SNV and SV tables now end with an `ASSESSMENT` column. `profile`
    requires the current header exactly, so tables written by an earlier
    version of vcf2curator (without `ASSESSMENT`) fail its header check.
    Regenerate them with the current version.

## Small variants

Written by [`snvs`](../commands/snvs.md). Somatic and germline tables differ
only in the read-depth columns.

=== "Somatic"

    | # | Column | # | Column | # | Column |
    |---|---|---|---|---|---|
    | 1 | `CHROM` | 11 | `IMPACT` | 21 | `N_DP` |
    | 2 | `START` | 12 | `CONSEQUENCE` | 22 | `N_ALT` |
    | 3 | `END` | 13 | `TRANSCRIPT` | 23 | `N_VAF` |
    | 4 | `REF` | 14 | `HGVSc` | 24 | `CLIN_SIG` |
    | 5 | `ALT` | 15 | `HGVSp` | 25 | `RSID` |
    | 6 | `CALL` | 16 | `AMINO_ACID` | 26 | `gnomAD` |
    | 7 | `TAG` | 17 | `HOTSPOT` | 27 | `BRCAEx` |
    | 8 | `NOTES` | 18 | `T_DP` | 28 | `CGC_ANN` |
    | 9 | `GENE` | 19 | `T_ALT` | 29 | `CURATE` |
    | 10 | `ENSEMBLID` | 20 | `T_VAF` | 30 | `ASSESSMENT` |

=== "Germline"

    | # | Column | # | Column | # | Column |
    |---|---|---|---|---|---|
    | 1 | `CHROM` | 11 | `IMPACT` | 21 | `T_VAF` |
    | 2 | `START` | 12 | `CONSEQUENCE` | 22 | `CLIN_SIG` |
    | 3 | `END` | 13 | `TRANSCRIPT` | 23 | `RSID` |
    | 4 | `REF` | 14 | `HGVSc` | 24 | `gnomAD` |
    | 5 | `ALT` | 15 | `HGVSp` | 25 | `BRCAEx` |
    | 6 | `CALL` | 16 | `AMINO_ACID` | 26 | `CGC_ANN` |
    | 7 | `TAG` | 17 | `HOTSPOT` | 27 | `CURATE` |
    | 8 | `NOTES` | 18 | `N_DP` | 28 | `ASSESSMENT` |
    | 9 | `GENE` | 19 | `N_ALT` | | |
    | 10 | `ENSEMBLID` | 20 | `N_VAF` | | |

- `CALL`, `TAG` and `NOTES` are left empty for the curator to fill in.
- `ASSESSMENT` is filled only with `--dictionary`; see
  [Dictionary matching](../commands/snvs.md#dictionary-matching).

## Structural variants

Written by [`svs`](../commands/svs.md).

| # | Column | Content |
|---|---|---|
| 1–3 | `CHROM_A`, `START_A`, `END_A` | First breakend. |
| 4–6 | `CHROM_B`, `START_B`, `END_B` | Second breakend. |
| 7 | `IGV_COORD` | Both breakends as `chrom:pos chrom:pos`, for IGV. |
| 8 | `SVTYPE` | `DEL`, `DUP`, `INS`, `INV` or `TRA`. |
| 9 | `SV_LENGTH` | Event length. |
| 10 | `SUPPORT_READS` | Supporting reads. |
| 11 | `VAF` | Variant allele fraction: INFO/TAF of a somatic call set, else FORMAT/AF of its one sample (germline or tumour-only). |
| 12 | `TOOL` | Always `gridss`. |
| 13 | `SAMPLE` | `somatic` or `germline`. |
| 14–15 | `GENE_A`, `GENE_B` | Gene at each breakend. |
| 16 | `GENE_A-GENE_B-sorted` | The gene pair in sorted order. |
| 17 | `CGC_ANN` | Cancer Gene Census annotation. |
| 18 | `CURATOR` | `YES` if the event should be reviewed, else `NO`. |
| 19 | `CURATE` | Curation comments, or Dictionary readings with `--dictionary`. |
| 20 | `ASSESSMENT` | `FUSION`, `ACTIVATION` or `INACTIVATION` with `--dictionary`, else empty. |

## Copy-number segments

Written by [`cnvs`](../commands/cnvs.md). The table keeps every column of the
input Jumble `.cns` file unchanged and fills `curate`, which is replaced in
place or appended as the last column. Its layout therefore follows the input
rather than a fixed schema.

## QC overview

Written by [`qc`](../commands/qc.md), one row per sample:

`SAMP`, `MEAN_TARGET_COVERAGE`, `FOLD_ENRICHMENT`, `dedupped_on_bait_rate`,
`FOLD_80_BASE_PENALTY`, `READ_PAIRS_EXAMINED`, `PERCENT_DUPLICATION`,
`contamination_%`, `MEDIAN_INSERT_SIZE`, `msing_score`

<!-- WGS (hidden for now)
=== "WGS"

    `SAMP`, `MEAN_COVERAGE`, `FOLD_80_BASE_PENALTY`, `contamination_%`,
    `MEDIAN_INSERT_SIZE`
-->

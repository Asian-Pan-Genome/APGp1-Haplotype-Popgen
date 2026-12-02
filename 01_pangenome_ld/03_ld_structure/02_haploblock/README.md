# Haplotype blocks

Compare LD blocks inferred from SNP-only, SNP–indel and SNP–indel–SV callsets, and assess how repeat filtering changes the comparison.

## Inputs

CHM13v2.0 autosomal VCFs, population sample keep-lists and the same analyzable intervals for each callset. Preprocessing retains MAF ≥ 0.01; block inference uses common markers at MAF ≥ 0.05.

## Workflow

| Entry | Analysis |
| --- | --- |
| [00.plink_preprocessing.sh](00.plink_preprocessing.sh) | Convert VCFs to PLINK format and apply sample and variant filters. |
| [01.plink_hapblock.sh](01.plink_hapblock.sh) | Infer Gabriel LD blocks using PLINK v1.90b7.2, with `--blocks-min-maf 0.05` and `--blocks-max-kb 10000`. |
| [repeat_sensitivity](repeat_sensitivity/README.md) | Compare original and repeat-filtered inputs under the same block settings. |
| [hapblocker.R](hapblocker.R) | Examine local shared haplotypes with HaploBlocker v1.7.2. |

The PLINK entries take chromosome and variant type; block inference also takes a group label. Set local input paths and keep-lists in the scripts. For local HaploBlocker analysis, prepare `case.ped`, `case.map` and `order`; indels/SVs are represented as A/T markers.

## Outputs

PLINK block tables, block intervals and local shared-haplotype displays. Calculate coverage from merged intervals after excluding masked bases, using the same length thresholds and denominator for each callset. Blocks spanning masked sequence describe linkage between informative flanking markers.

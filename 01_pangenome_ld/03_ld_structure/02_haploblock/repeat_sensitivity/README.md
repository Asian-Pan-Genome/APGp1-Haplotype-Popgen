# Repeat-mask sensitivity of haplotype blocks

Assess whether the block differences between assembly and short-read callsets depend on repeat-associated markers.

## Inputs

Prepared autosomal VCFs, a PLINK FID/IID keep-list, PanMask intervals and GIAB v3.6 repeat masks in CHM13v2.0 coordinates. Copy [config.example.sh](config.example.sh) to `config.local.sh` and set local paths and filtering settings. The bundled 155-sample keep-list defines a particular subset; use the membership appropriate to the comparison.

## Workflow

| Directory | Comparison |
| --- | --- |
| [APGp1](APGp1/) | Original callsets. |
| [APGp1_R1_response](APGp1_R1_response/) | Tandem-repeat/homopolymer-filtered callsets. |
| [APGp1_str](APGp1_str/) | STR-filtered callsets. |

Within each condition, prepare the PLINK inputs, infer blocks with the same common-marker settings, then summarize block intervals and marker counts. The condition's `cmd` entry provides the `prepare`, `blocks` and `marker-counts` stages; `block/cmd` summarizes inferred blocks.

## Outputs

PLINK blocks, BED intervals, block-length summaries and marker counts under `OUTPUT_ROOT`. For coverage comparisons, merge overlapping intervals and subtract masked bases; report this separately from descriptive span sums. Coverage settings are recorded by `FINAL_COVERAGE_SCRIPT` and `FINAL_COVERAGE_USAGE` in the local configuration.

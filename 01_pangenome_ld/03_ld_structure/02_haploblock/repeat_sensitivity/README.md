# Repeat-mask sensitivity of haplotype blocks

Assess whether the block differences between assembly and short-read callsets depend on repeat-associated markers.

## Inputs

Prepared autosomal VCFs, a PLINK FID/IID keep-list, PanMask intervals and GIAB v3.6 repeat masks in CHM13v2.0 coordinates.

Copy [config.example.sh](config.example.sh) to `config.local.sh` and set local paths and filtering settings.

## Workflow

| Directory | Comparison |
| --- | --- |
| [APGp1](APGp1/) | Original callsets. |
| [APGp1_TR_homopolymer](APGp1_TR_homopolymer/) | Callsets filtered for tandem repeats and homopolymers. |
| [APGp1_str](APGp1_str/) | STR-filtered callsets. |

Within each condition, prepare the PLINK inputs, infer blocks with the same common-marker settings, then summarize block intervals and marker counts.

The condition's `cmd` entry provides the `prepare`, `blocks` and `marker-counts` stages; `block/cmd` summarizes inferred blocks.

## Outputs

PLINK blocks, BED intervals, block-length summaries and marker counts under `OUTPUT_ROOT`. For coverage comparisons, merge overlapping intervals and subtract masked bases; report this separately from descriptive span sums. Coverage settings are recorded by `FINAL_COVERAGE_SCRIPT` and `FINAL_COVERAGE_USAGE` in the local configuration.

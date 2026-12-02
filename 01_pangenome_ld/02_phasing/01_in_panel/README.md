# Shared-site phasing comparison

Compare short-read statistical phase and assembly-derived phase against trio-informed phase at shared alleles.

## Inputs

Phased short-read and assembly callsets, trio-informed benchmark VCFs and the [136-proband list](136.sample.child-01.list), all on CHM13v2.0. Set the local callset and benchmark paths in the scripts. This workflow uses BCFtools, WhatsHap and R.

## Workflow

1. Intersect the short-read and assembly callsets by exact alleles with [00.intersect_phased_sr_and_assembly_variants.sh](00.intersect_phased_sr_and_assembly_variants.sh).
2. Compare each phase estimate with the same benchmark using [01.sr_error_rate_whatshap_evaluation.sh](01.sr_error_rate_whatshap_evaluation.sh) and [02.assembly_error_rate_whatshap_evaluation.sh](02.assembly_error_rate_whatshap_evaluation.sh).
3. Pool chromosome counts within individuals with [03.summarize_switch_flip_error_statistics.sh](03.summarize_switch_flip_error_statistics.sh), then compare paired rates with [04.136_paired.calculate.ser_fer.p_value.R](04.136_paired.calculate.ser_fer.p_value.R).

## Outputs

WhatsHap pairwise summaries, switch intervals and per-individual paired statistics. These scripts implement the earlier shared-site workflow; the expanded mixed-marker comparison and reference-panel partitions are defined in [pedigree concordance](../03_pedigree_concordance/README.md).

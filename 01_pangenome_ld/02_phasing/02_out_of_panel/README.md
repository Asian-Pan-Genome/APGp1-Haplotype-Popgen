# Scaffold extension of assembly phase

Use selected assembly haplotypes as a scaffold for statistical phasing, then compare phase at the remaining sites with the original assembly.

## Inputs

The assembly BCF, an overlap-site list, a CHM13 genetic map and the [160-sample list](160.sample.child-01.list). This workflow uses SHAPEIT5, BCFtools and WhatsHap. Set input and output locations in each script to the same local layout.

## Workflow

| Entry | Analysis |
| --- | --- |
| [00.phase_out_of_panel_variants.sh](00.phase_out_of_panel_variants.sh) | Retain complete scaffold sites, extend phase with SHAPEIT5 and extract sites outside the supplied overlap list. |
| [01.evaluate_out_of_panel_phasing_accuracy.sh](01.evaluate_out_of_panel_phasing_accuracy.sh) | Compare native and statistically inferred phase for each chromosome and sample. |
| [02.summarize_switch_flip_error_statistics.sh](02.summarize_switch_flip_error_statistics.sh) | Aggregate chromosome counts within individuals. |

## Outputs

Scaffold and phased BCFs, WhatsHap pairwise summaries and per-individual concordance statistics. Here, the supplied overlap list defines the excluded sites. The [fixed-callset study design](../04_matched_callset_rephasing/README.md) separately specifies exact scaffold-allele exclusion and reference-panel membership.

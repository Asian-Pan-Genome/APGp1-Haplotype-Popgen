# Assembly-scaffold extension

Statistically phase an assembly callset using selected native assembly haplotypes as a scaffold, then compare phase outside the supplied overlap-site list with the original assembly.

## Inputs

An assembly BCF, overlap-site list, CHM13 genetic map and [160-individual list](160.sample.child-01.list). Set `APGP1_DATA_ROOT` or override the input variables in each script. BCFtools, SHAPEIT5 and WhatsHap are required.

## Workflow

| Order | Script | Analysis |
| --- | --- | --- |
| 1 | [00.phase_out_of_panel_variants.sh](00.phase_out_of_panel_variants.sh) | Retain complete scaffold sites, extend phase and exclude positions in the overlap list. |
| 2 | [01.evaluate_out_of_panel_phasing_accuracy.sh](01.evaluate_out_of_panel_phasing_accuracy.sh) | Compare native and statistical phase for one chromosome and sample. |
| 3 | [02.summarize_switch_flip_error_statistics.sh](02.summarize_switch_flip_error_statistics.sh) | Sum chromosome counts within individuals. |

Run `bash 00.phase_out_of_panel_variants.sh chr22`, followed by `bash 01.evaluate_out_of_panel_phasing_accuracy.sh chr22 SAMPLE`. Repeat for chr1–22 and all samples before summarizing. `RESULT_ROOT` selects the chromosome output root. Supply `OVERLAPPED_SITES` in BCFtools region/target-list format.

Outputs include scaffold/rephased BCFs, WhatsHap tables and per-individual rates. The original flip-rate column uses assessed pairs as its denominator. Here, “out of panel” is defined by the supplied position list; [fixed-callset rephasing](../04_matched_callset_rephasing/README.md) separately implements exact-allele panel membership and exclusion of every actual scaffold allele.

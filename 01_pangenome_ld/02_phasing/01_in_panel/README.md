# Shared-site phasing comparison

Compare short-read statistical phase and assembly phase with the same trio-informed reference at shared alleles. This is the original shared-site workflow; [pedigree concordance](../03_pedigree_concordance/README.md) provides the mixed-marker comparison and expanded marker subsets.

## Inputs

Phased short-read and assembly VCF/BCF files, a trio-informed reference and the [136-proband list](136.sample.child-01.list), all on CHM13v2.0. Set `APGP1_DATA_ROOT` or override the file variables at the start of each script. BCFtools, WhatsHap and base R are required.

## Workflow

| Order | Script | Output |
| --- | --- | --- |
| 1 | [00.intersect_phased_sr_and_assembly_variants.sh](00.intersect_phased_sr_and_assembly_variants.sh) | Exact-allele intersections under `intersected_site_vcf/chrN/isec/`. |
| 2 | [01.sr_error_rate_whatshap_evaluation.sh](01.sr_error_rate_whatshap_evaluation.sh) | Short-read WhatsHap pairwise and block tables. |
| 3 | [02.assembly_error_rate_whatshap_evaluation.sh](02.assembly_error_rate_whatshap_evaluation.sh) | Assembly WhatsHap pairwise and block tables. |
| 4 | [03.summarize_switch_flip_error_statistics.sh](03.summarize_switch_flip_error_statistics.sh) | Chromosome and per-individual autosomal summaries, followed by the paired R comparison. |

Run the chromosome scripts as `bash SCRIPT.sh chr22`; the two WhatsHap scripts also take a sample ID. Repeat across chr1–22 and the sample list before running the summary script. Set `RESULT_ROOT` to the comparison output root and `OUTDIR` for the summary destination.

The original summary removes the four highest short-read switch-rate rows before creating `136.autosome.merge.stat.tsv`; this rule is retained. Both switch and flip rates use assessed pairs as the denominator. The [R script](04.136_paired.calculate.ser_fer.p_value.R) tests normality of paired differences, then selects a paired t-test or Wilcoxon signed-rank test.

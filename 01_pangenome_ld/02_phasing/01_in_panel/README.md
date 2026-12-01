# Shared-site phasing comparisons

The supplied wrappers match short-read and assembly alleles, compare phase against the pedigree-informed reference with WhatsHap, and aggregate switch/flip statistics across autosomes. Paired summaries use the same evaluated individuals and sites.

**Inputs:** Phased callsets, matching reference VCFs, sample lists and genomic masks. Evaluate genotype-concordant phased heterozygotes, retaining exact allele identity. **Outputs:** Per-sample WhatsHap comparisons, autosomal discordance summaries and paired statistical tests.

The revised study reports 136 APGp1 probands and separates all shared markers, in-panel markers and out-of-panel markers. Because the native assemblies were trio phased, their agreement with the pedigree reference is concordance rather than an independent assembly-error estimate. Expanded pedigree filtering is described in [pedigree concordance](../03_pedigree_concordance/README.md).

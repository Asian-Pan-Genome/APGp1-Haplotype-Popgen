# Scaffolded rephasing at out-of-panel sites

These scripts fix assembly-native phase at non-missing alleles shared with the 1KGP panel, statistically phase the remaining assembly-derived variants with SHAPEIT5, and compare the result with the original assembly phase.

**Inputs:** Assembly-derived VCFs, exact in-panel allele definitions, CHM13 genetic maps and the 160-individual APGp1 sample list. **Outputs:** Scaffold and rephased BCFs, WhatsHap comparisons and autosomal switch/flip summaries. Exclude scaffold alleles when interpreting the rephasing comparison.

This holds the genotype callset constant and measures disagreement with assembly-native haplotypes. It does not assign the discordant sites to an error in one particular phase estimate. The common pedigree-reference comparison is described in [matched-callset rephasing](../04_matched_callset_rephasing/README.md).

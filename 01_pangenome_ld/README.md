# Assembly-derived variants, phasing and linkage

These workflows compare assembly-derived and short-read callsets and examine how the recovered variant spectrum changes haplotype and linkage structure. Study analyses use T2T-CHM13v2.0 coordinates unless a reference comparison is explicitly specified.

1. [Variant calling and validation](01_variant_calling/README.md) prepares comparable callsets, resolves complex graph alleles and assesses HiFi support for pangenome-private SNPs.
2. [Phasing comparisons](02_phasing/README.md) distinguish pedigree concordance from phase disagreement between assembly-native and statistically inferred haplotypes.
3. [Linkage analyses](03_ld_structure/README.md) compare LD decay, marker-defined haplotype blocks and SV linkage with nearby small variants.

Use the sample subset and masks specified for each analysis. The combined unrelated panel contains 258 individuals; matched APGp1 comparisons use their own overlapping sample sets. Inputs include phased VCFs, sample lists and genomic masks; outputs are filtered callsets and comparison tables or figures.

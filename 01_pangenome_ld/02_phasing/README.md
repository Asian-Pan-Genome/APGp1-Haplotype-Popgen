# Haplotype phasing and concordance

These analyses separate two questions: agreement with pedigree-informed phase, and disagreement between assembly-native and statistically inferred phase. Comparisons use matched autosomal alleles and genotype-concordant phased heterozygotes.

For short-read data, SHAPEIT5 uses the [CHM13-native 1KGP panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T%2FCHM13%2Fassemblies%2Fvariants%2F1000_Genomes_Project%2Fchm13v2.0%2FPhased_SHAPEIT5_v1.1%2F) and then fixes the in-panel phase as a scaffold to phase the remaining variants. For the controlled assembly-callset comparison, assembly-native in-panel alleles provide the scaffold, holding the variant set constant. WhatsHap summaries report switch and flip discordance; isolated flips are also stratified by variant class.

The pedigree comparison includes 136 APGp1 probands. Parental information contributed to both their native assemblies and the pedigree reference, so assembly agreement measures pedigree concordance. Comparisons with assembly-native phase in 160 individuals measure phase disagreement. The [matched-callset](04_matched_callset_rephasing/README.md) and [trio/Hi-C](05_trio_hic_comparison/README.md) controls address distinct aspects of this comparison.

**Inputs:** Phased VCFs, sample/pedigree lists, the CHM13-native reference panel, [genetic maps](https://zenodo.org/records/14891074) and matched masks. **Outputs:** Phased callsets and per-individual, chromosome and variant-class discordance tables. `vcf_cor.py` supports post-imputation restoration of assembly phase. The supplied wrappers cover shared-site comparisons and scaffolded rephasing; the additional controls are described in their module READMEs.

# Matched per-individual variant recovery

Compare heterozygous variants recovered by short-read calling, PanGenie and assembly-derived callsets in the same 160 APGp1 diploid individuals.

## Inputs and Analysis

1) Use autosomal, biallelic, high-quality records with complete genotype data within the same Panmask pm151a-v2 easy regions on T2T-CHM13v2.0.
2) Compare GATK SNPs/indels, Manta SVs, HPRCy1+HGSVC3-panel PanGenie genotypes, primary Minigraph–Cactus calls and fully decomposed vcfwave calls. Count each diploid individual separately.
3) Apply identical genomic and genotype filters before counting heterozygotes.

## Outputs

Per-individual SNP, indel and SV counts.

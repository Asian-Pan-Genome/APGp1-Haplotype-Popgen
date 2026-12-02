# Concordance with pedigree-informed phase

Study design for comparing assembly-native and short-read statistical phase against the same pedigree-informed reference in 136 APGp1 probands.

## Inputs

Phased proband and parent callsets, a child/father/mother pedigree, sample membership, reference-panel alleles and CHM13 genetic maps. The pedigree contains three columns despite its `.fam` suffix; the evaluation targets are the 136 probands.

## Analysis

1. Construct pedigree-informed phase from GATK SNPs/indels and HPRCy1+HGSVC3-panel PanGenie SVs using SHAPEIT5 v5.1.1 and parental transmission.
2. Compare exact alleles and genotype-concordant phased heterozygotes, separating all shared, panel-represented and out-of-panel markers.
3. Use WhatsHap v2.8 counts on each mixed SNP–indel–SV chain. Pool counts within individuals across chromosomes before deriving the rates defined in the [parent README](../README.md#metrics).

## Outputs

Per-individual switch/flip counts and rates, eligible-marker denominators and variant-class summaries. Assign isolated flips by their center marker on the mixed chain.

Parental information contributed to both native assembly phasing and the comparator, so the benchmark measures pedigree concordance. The [shared-site scripts](../01_in_panel/README.md) describe the earlier comparison procedure.

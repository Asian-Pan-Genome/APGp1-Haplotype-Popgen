# Concordance with pedigree-informed phase

Compare assembly-native phase and short-read statistical phasing against pedigree-informed phase in the same 136 APGp1 probands (Extended Data Fig. 2b–e; Supplementary Table 4; Response Fig. 2).

## Study method

Generate the pedigree comparator from GATK SNPs/indels and HPRCy1+HGSVC3-panel PanGenie SV genotypes using SHAPEIT5 v5.1.1 and parental transmission. The SHAPEIT pedigree has three columns, child/father/mother, despite its `.fam` suffix. The 136 trios contain 272 parents, or 408 people; only the 136 probands are evaluation targets.

Compare exact alleles and genotype-concordant phased heterozygotes. Evaluate the mixed SNP–indel–SV marker chain separately in all shared, panel-represented and out-of-panel partitions. WhatsHap v2.8 supplies counts; aggregate counts within individuals across chromosomes before calculating rates. Classify isolated flips by the center marker on the mixed chain, using the metric definitions in the parent README.

The reported median non-flip switch/flip rates are approximately 0.002%/0.016% for assemblies and 0.297%/0.756% for scaffolded short-read phase. Parental information also contributed to native assembly phasing, so this comparison measures pedigree concordance rather than independent assembly accuracy.

## Inputs, outputs and availability

Required inputs are authorized phased proband/parent VCFs, sample membership, pedigree, exact panel-site definitions and maps on CHM13v2.0. Outputs are per-individual raw counts/rates and pooled-marker variant-class summaries. Do not average chromosome percentages or treat unevaluable classifications as zero.

Documentation only: the expanded benchmark scripts and individual-level result snapshots are not included in this public directory. The [earlier in-panel implementation](../01_in_panel/README.md) remains available as a separate historical procedure.

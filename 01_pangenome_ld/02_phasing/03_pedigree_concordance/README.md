# Concordance with pedigree-informed phase

The revised benchmark compares assembly-native phase and short-read statistical phasing in the same 136 APGp1 probands. Pedigree-informed haplotypes use parental transmission information; short-read strategies are evaluated both with and without the external 1KGP panel.

Match exact alleles and genotype-concordant phased heterozygotes within the same accessible intervals. Include PanGenie-genotyped SVs alongside SNPs and small indels, and summarize all shared, in-panel and out-of-panel sites separately.

Inputs are the phased proband/parent VCFs, pedigree and panel-site definitions. Outputs are per-individual switch/flip discordance and variant-class summaries. Parental information also contributed to native assembly phasing, so the assembly comparison measures pedigree concordance. The expanded benchmark scripts are not yet included in this folder.

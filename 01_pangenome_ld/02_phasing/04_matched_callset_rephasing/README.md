# Rephasing with the variant set held constant

This control changes phase inference while keeping the assembly-derived genotypes fixed. In 160 APGp1 individuals, non-missing assembly-native alleles represented in the 1KGP panel provide the scaffold for SHAPEIT5. Evaluation excludes those scaffold alleles.

Compare the rephased and native configurations directly, then assess both against the same pedigree-informed phase in the 136 trio probands at matched informative heterozygotes. Summaries distinguish switch/flip discordance from isolated flips by SNP, indel and SV class.

Inputs are assembly VCFs, panel/scaffold definitions, maps and pedigree information. Outputs are matched per-individual comparison tables. The original scaffolded-rephasing wrappers are in `../02_out_of_panel/`; the expanded common-reference evaluation scripts are not yet included here.

# Polarized selection inputs

Convert supported ancestral-state assignments into phased biallelic VCFs with ancestral REF and derived ALT. Update genotype coding consistently when the human reference allele is derived, retain the original SV identifiers and exclude indeterminate ancestry.

SNP polarization uses the ancestral FASTA and INFO/AA annotation. Selection inputs use the stringent Panmask pm151b-v3 mask and the analysis-specific allele-frequency and complete-genotype filters. Missing assembly genotypes are filled with phase-aware post-correction as described in the Supplementary Methods.

Inputs are ancestry calls and prepared SNP/SV VCFs; outputs are polarized selection callsets. Dedicated preprocessing scripts are not yet included in this folder.

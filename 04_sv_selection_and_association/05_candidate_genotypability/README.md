# Genotypability in matched APGp1 short reads

This analysis asks whether assembly-discovered candidates can be recovered from short reads once represented in a pangenome panel. Genotype the same 160 APGp1 individuals with PanGenie using the HPRCy1+HGSVC3 panel, without APGp1 reference haplotypes.

Match final candidate alleles/IDs to the genotype results and retain locus-level quality/recovery information. The paper reports 331 of 378 candidates recovered and 47 unresolved.

Inputs are the final candidates, matched assembly/short-read genotypes and panel/QC definitions. Outputs are recovery and unresolved-candidate summaries. This measures genotypability, separately from selection replication in CHB. Dedicated candidate-summary scripts are not yet included in this folder.

# Paired trio and Hi-C assembly assessment

Analysis design for comparing trio-informed and parent-blind Hi-C assemblies from the same ten APGp1 individuals. This directory currently documents the comparison and contains no executable workflow.

## Inputs and comparison

Use paired assemblies and sample/haplotype QC tables. Hi-C assemblies combine HiFi, ultra-long ONT and Hi-C reads; parental hap-mers assess phase after assembly.

Compare diploid assembly size within individuals, and haploid assembly size, contig N50, consensus QV, switch error and Hamming error across matched haplotypes. Preserve sample and haplotype identifiers when calculating paired differences.

Outputs are paired QC tables and per-individual or per-haplotype differences. Parental evaluation is independent of the Hi-C assembly process, whereas trio-informed assembly and its assessment share parental information.

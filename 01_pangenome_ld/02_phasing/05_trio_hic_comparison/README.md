# Paired trio and Hi-C assembly comparison

Study design for comparing trio-informed and parent-blind Hi-C assemblies from the same ten APGp1 individuals.

## Inputs

Paired assemblies and sample/haplotype QC tables. The Hi-C assemblies use HiFi, ultra-long ONT and Hi-C reads. Parental hap-mers are used after assembly to assess phase concordance.

## Analysis

Compare diploid assembly size within each individual and haploid size, contig N50, consensus QV, switch error and Hamming error across the paired haplotypes. Preserve sample and haplotype identifiers when summarizing differences between the two assembly strategies.

## Outputs

Paired assembly/QC tables and per-individual or per-haplotype differences for each metric.

Parental evaluation is independent of the Hi-C assembly process; trio-informed assembly and its assessment share parental information. This comparison addresses assembly strategy, while the [136-proband benchmark](../03_pedigree_concordance/README.md) addresses pedigree concordance of variant phase.

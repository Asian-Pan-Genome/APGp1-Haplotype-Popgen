# Callset comparison and HiFi support

These analyses assess where the short-read and assembly-derived callsets agree and how conventional read-alignment analysis reproduces pangenome-private SNPs.

[Matched-callset comparisons](01_matched_callsets/README.md) hold samples, allele identities and genomic intervals consistent. [HiFi support analysis](02_private_snp_hifi/README.md) combines DeepVariant re-calls with targeted read evidence and reports genotype agreement with the appropriate evaluable denominators.

Inputs are normalized callsets, matched sample lists, masks and prepared HiFi calls/alignments. Outputs are private/shared allele sets and site- or carrier-level support tables. Because the HiFi reads also contributed to assembly construction, their reanalysis measures agreement between analytical approaches using the same sequencing data.

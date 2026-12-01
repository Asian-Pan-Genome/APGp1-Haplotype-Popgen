# Reference-specific configurations

`chm13.config` and `hg38.config` specify the reference and variant resources used by the short-read scripts. Set local FASTA, known-site and VQSR truth-resource paths before running the workflow.

All resources in a configuration must use the same reference assembly and chromosome naming. Keep CHM13 and GRCh38 calls and output directories separate so that downstream allele comparisons use an explicit coordinate system.

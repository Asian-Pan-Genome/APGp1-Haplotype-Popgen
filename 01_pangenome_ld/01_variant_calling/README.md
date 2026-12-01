# Variant calling and validation

The workflow establishes comparable short-read and assembly-derived variant sets before phasing and population-genetic analyses.

1. [Short-read processing](01_short_read/README.md) aligns reads, jointly calls small variants and applies reference-specific recalibration.
2. [Pangenome processing](02_pangenome_assembly/README.md) converts graph alleles into filtered, phased records and examines the variants resolved by full decomposition.
3. [Callset validation](03_validation/README.md) matches exact alleles and measures how conventional HiFi alignment-based analysis reproduces pangenome-private SNPs.

Use matching individuals and reference coordinates for comparisons. Centromeres and telomeres are masked; [Panmask pm151a-v2](https://zenodo.org/records/15683328) defines the general short-read accessibility strata, while selection analyses use the stricter pm151b-v3 mask. Outputs include filtered VCFs, private/shared allele sets, frequency comparisons and HiFi evidence summaries.

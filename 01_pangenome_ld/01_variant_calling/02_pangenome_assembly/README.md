# Pangenome variant processing

Process graph-derived variation from 536 sampled haplotypes plus CHM13v2.0, CN1v1.0 and GRCh38 references.

## Inputs and Analysis

1) Use `Minigraph–Cactus` (v2.7.2) graphs on the CHM13v2.0 backbone and the graph-derived bubble/decomposed VCFs.
2) Exclude unanchored/mitochondrial sequences.
3) Use `vg deconstruct` and `vcfbub` processing; mask centromeres/telomeres and remove bubbles with >20% missing alleles.
4) Decompose nested alleles, preserve bubble-to-allele IDs, collapse redundant SVs and combine overlapping allele genotypes.
5) Fully decompose long replacement-like alleles with `vcfwave` v1.0.13.
6) Convert haplotype records to phased diploid format, apply unrelated-sample filtering and recalculate INFO counts.

## Outputs

Normalized bubble/decomposed callsets, stable allele/bubble maps, filtered diploid VCFs and variant-class summaries.

## Available files

| Entry | Role |
| --- | --- |
| [01.variant_filter.sh](01.variant_filter.sh) | variant filter |
| [hap2dip.py](hap2dip.py) | Haplotype-to-diploid conversion |
| [subset_unrelated.sh](subset_unrelated.sh) | Relatedness-based sample subset |
| [variant_stats.sh](variant_stats.sh) | Callset summaries |
| [SVAN.sh](SVAN.sh) | Sequence-feature SV annotation |
| [02_vcfwave_full_decomposition/README.md](02_vcfwave_full_decomposition/README.md) | processing sources and added-record analysis |

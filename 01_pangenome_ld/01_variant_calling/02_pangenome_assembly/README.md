# Pangenome variant processing

Process graph-derived variation from 536 sampled haplotypes plus CHM13v2.0, CN1v1.0 and GRCh38 references (Supplementary Tables 1–3; Supplementary Figs. 1–3).

## Inputs and study settings

Use Minigraph–Cactus v2.7.2 graphs on the CHM13v2.0 backbone and the graph-derived bubble/decomposed VCFs. Exclude unanchored/mitochondrial sequences as described in the companion resource generation. Obtain large graph inputs and reference-compatible annotations externally.

## Analysis

Use vg deconstruct and vcfbub processing, mask centromeres/telomeres and remove bubbles with >20% missing alleles. Decompose nested alleles, preserve bubble-to-allele IDs, collapse redundant SVs and combine overlapping allele genotypes. Fully decompose long replacement-like alleles with vcfwave v1.0.13. This reveals primitive records within existing graph alleles rather than performing additional variant discovery. Convert haplotype records to phased diploid format, apply unrelated-sample filtering and recalculate INFO counts.

## Outputs

Normalized bubble/decomposed callsets, stable allele/bubble maps, filtered diploid VCFs and variant-class summaries.

## Available files

| Entry | Role |
| --- | --- |
| [01.variant_filter.sh](01.variant_filter.sh) | Existing variant filter |
| [hap2dip.py](hap2dip.py) | Haplotype-to-diploid conversion |
| [subset_unrelated.sh](subset_unrelated.sh) | Relatedness-based sample subset |
| [variant_stats.sh](variant_stats.sh) | Callset summaries |
| [SVAN.sh](SVAN.sh) | Sequence-feature SV annotation |
| [02_vcfwave_full_decomposition/README.md](02_vcfwave_full_decomposition/README.md) | External processing sources and added-record analysis |

## Availability

Local processing scripts are listed above. Graph resource generation and the VCF preparation/collapse workflows are external. The original shell configurations, complete source graph/callsets and frozen input manifests are not bundled.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

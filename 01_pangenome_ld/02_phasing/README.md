# Phasing comparisons and study definitions

All comparisons use autosomal variants on T2T-CHM13v2.0 and retain their specific eligible sample/marker sets. The revised benchmark separates pedigree concordance from statistical rephasing of a fixed assembly callset.

| Analysis | Scope | Public implementation |
| --- | --- | --- |
| [Pedigree concordance](03_pedigree_concordance/README.md) | 136 probands; mixed SNP–indel–SV markers; all, in-panel and out-of-panel comparisons | Revised methods documented; expanded code not included |
| [Fixed-callset rephasing](04_matched_callset_rephasing/README.md) | 160 assembly-relative comparisons and a separate 136-proband pedigree comparison | Revised methods documented; expanded code not included |
| [Trio/Hi-C comparison](05_trio_hic_comparison/README.md) | Paired assembly QC for ten individuals | Methods documented |
| [Earlier in-panel scripts](01_in_panel/README.md) | Earlier allele-intersection and WhatsHap procedures | Existing scripts retained |
| [Earlier scaffold-extension scripts](02_out_of_panel/README.md) | Earlier out-of-panel phasing/evaluation | Existing scripts retained |

## Metrics

Let N be covered markers, P assessed adjacent pairs, S all switches, s non-flip switches and F WhatsHap flip events, with S = s + 2F. Total SER is S/P, nonflip_SER is s/P and FER per marker is F/N. A class-specific isolated flip is a maximal run of exactly two consecutive switches around one marker, classified by its center on the mixed marker chain. Sparse SV-only comparisons change marker adjacency and do not yield the same statistic.

The approximately 0.78% and 1.38% fixed-callset values correspond to nonflip_SER, not total SER. Pool original counts within each individual across chromosomes before dividing; do not connect markers across chromosomes or phase blocks. Exclude every actual scaffold allele in the fixed-callset experiments. Panel-catalog membership and actual-scaffold exclusion are different filters.

Parental information contributes to both native trio-informed assemblies and the pedigree comparator, so their agreement measures concordance. The ten-person parent-blind Hi-C comparison provides a separate evidence layer.

## Inputs and access

Use SHAPEIT5 v5.1.1, WhatsHap v2.8 and exact allele matching with BCFtools. Supply authorized sample lists, pedigree and large genotype/scaffold inputs locally. Revised individual-level snapshots are not bundled. See the [main resource list](../../README.md#data-access), [CHM13-native panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/) and [genetic maps](https://zenodo.org/records/14891074).

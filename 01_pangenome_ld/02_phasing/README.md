# Phasing comparisons and study definitions

All comparisons use autosomal variants on T2T-CHM13v2.0.

| Analysis | Scope | Public implementation |
| --- | --- | --- |
| [Pedigree concordance](03_pedigree_concordance/README.md) | 136 probands; pooled SNP–indel–SV variant markers; all, in-panel and out-of-panel comparisons |
| [Fixed-callset rephasing](04_matched_callset_rephasing/README.md) | 160 assembly-relative comparisons and a separate 136-proband pedigree comparison |
| [Trio/Hi-C comparison](05_trio_hic_comparison/README.md) | Paired assembly QC for ten individuals |
| [in-panel scripts](01_in_panel/README.md) | allele-intersection and WhatsHap procedures |
| [scaffold-extension scripts](02_out_of_panel/README.md) | out-of-panel phasing/evaluation |

## Metrics

Let N be covered markers, P assessed adjacent pairs, S all switches, s non-flip switches and F WhatsHap flip events, with S = s + 2F. Total SER is S/P, nonflip_SER is s/P and FER per marker is F/N.

A class-specific isolated flip is a maximal run of exactly two consecutive switches around one marker, classified by its center on the mixed marker chain.

## Inputs and access

See the [main resource list](../../README.md#data-access),
[CHM13-native 1kGP 3202 panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/)
[genetic maps](https://zenodo.org/records/14891074).

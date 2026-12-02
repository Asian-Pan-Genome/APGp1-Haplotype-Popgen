# Phasing comparisons

Compare assembly-derived and statistically inferred phase using autosomal variants on T2T-CHM13v2.0. Each analysis defines its reference phase and eligible markers.

| Workflow | Comparison |
| --- | --- |
| [Shared-site scripts](01_in_panel/README.md) | Allele intersection and paired WhatsHap comparisons against trio-informed phase. |
| [Scaffold-extension scripts](02_out_of_panel/README.md) | Extend selected assembly phase to other variants and compare with native phase. |
| [Pedigree concordance](03_pedigree_concordance/README.md) | Study design for 136 probands, with all, reference-panel and out-of-panel marker subsets. |
| [Fixed-callset rephasing](04_matched_callset_rephasing/README.md) | Genotype-preserving comparisons against assembly or pedigree phase. |
| [Trio/Hi-C comparison](05_trio_hic_comparison/README.md) | Paired assembly assessment in ten individuals. |

## Inputs

Phased variant callsets, sample lists, pedigree information and CHM13 genetic maps as required by each workflow. Reference resources include the [CHM13-native 1kGP panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/) and [genetic maps](https://zenodo.org/records/14891074).

The separate [vcf_cor.py](vcf_cor.py) utility restores original phase after imputation; its input options are documented by `--help`.

## Metrics

Let `N` be covered markers, `P` assessed adjacent pairs, `S` all switches, `s` non-flip switches and `F` WhatsHap flip events, with `S = s + 2F`. Total SER is `S/P`, non-flip SER is `s/P` and FER per marker is `F/N`.

Aggregate counts across chromosomes within each individual before calculating rates. Classify an isolated flip by the center marker of a maximal run of exactly two consecutive switches on the mixed SNP–indel–SV chain.

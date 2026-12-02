# α-globin structural and coding haplotypes

Characterize copy-number changes, non-allelic exchange and HBZ/HBZP1 coding states (Fig. 5f–g; Extended Data Fig. 5; Supplementary Figs. 49–51).

## Inputs and study settings

Use 534 gapless assemblies, signed bundle haplotypes, locus-specific reference sequences, retained gene-conversion tracts and population labels. The supplied haplotype metadata filename is `haploypes.tsv`.

## Analysis

Trace HBA1/HBA2 deletion/duplication and HBZ/HBZP1 exchange on the seven structural haplotypes. Align extracted segments with Winnowmap v2.0.3 (`-k 9 -w 2 -ax map-ont`) to references with the competing paralog masked. Track the HBZP1 stop-gain, conversion-restored open reading frame and subsequent 4-bp frameshift separately. Infer flanking phylogenies from SNPs/indels at AF ≥0.01 within 100-kb flanks using IQ-TREE v1.6.12, HKY+F+I and 1,000 bootstraps.

## Outputs

Structural-haplotype/population tables, variant and conversion annotations, flanking phylogenies and inferred functional-copy states. Inferred coding capacity is distinct from demonstrated expression or protein function.

## Available files

| Entry | Role |
| --- | --- |
| [Variant.sh](Variant.sh) | Existing locus-specific variant command sequence |
| [Gene_conversion.sh](Gene_conversion.sh) | Existing locus-specific conversion commands |
| [haploypes.tsv](haploypes.tsv) | Supplied haplotype information |
| [../../03_gene_conversion/README.md](../../03_gene_conversion/README.md) | Shared conversion method and filters |

## Availability

The existing scripts and metadata are included. `Variant.sh` uses locus-specific files and hardcoded reference positions; verify those inputs before running and do not interpret the positions as genome-wide coordinates. A complete final phylogeny/figure driver is not supplied here.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

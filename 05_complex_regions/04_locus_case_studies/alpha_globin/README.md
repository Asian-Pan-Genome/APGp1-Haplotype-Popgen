# α-globin structural and coding haplotypes

This directory contains scripts and workflows for characterizing copy-number changes, non-allelic exchange and HBZ/HBZP1 coding states.

## Inputs

534 gapless assemblies, signed bundle haplotypes, locus-specific reference sequences, retained gene-conversion tracts and population labels. The supplied haplotype metadata filename is `haploypes.tsv`.

## Analysis

1) Trace HBA1/HBA2 deletion/duplication and HBZ/HBZP1 exchange on the seven structural haplotypes.
2) Align extracted segments with Winnowmap v2.0.3 (`-k 9 -w 2 -ax map-ont`) to references with the competing paralog masked.
3) Track the HBZP1 stop-gain, conversion-restored open reading frame and subsequent 4-bp frameshift separately.
4) Infer flanking phylogenies from SNPs/indels at AF ≥0.01 within 100-kb flanks using IQ-TREE v1.6.12, HKY+F+I and 1,000 bootstraps.

## Outputs

Structural-haplotype/population tables, variant and conversion annotations, flanking phylogenies and inferred functional-copy states.

## Available files

| Entry | Role |
| --- | --- |
| [Variant.sh](Variant.sh) | locus-specific variant command sequence |
| [Gene_conversion.sh](Gene_conversion.sh) | locus-specific conversion commands |
| [haploypes.tsv](haploypes.tsv) | Supplied haplotype information |
| [../../03_gene_conversion/README.md](../../03_gene_conversion/README.md) | Shared conversion method and filters |

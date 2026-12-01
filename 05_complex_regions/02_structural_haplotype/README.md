# Structural haplotype analysis pipelines

This repository contains three workflows for characterizing structural
haplotypes, their flanking variation, and sequence exchange between loci.

## Pipelines

### PGR-TK bundle refinement

Builds a shared consensus library from population PGR-TK bundle decompositions.
The workflow groups and ranks structural haplotypes, refines bundle boundaries
through sequence alignment and remapping, and produces a final PGR-compatible
BED together with the refined bundle FASTA. TRF annotations can optionally guide
repeat filtering and refinement.

See the [PGR-TK refinement README](pgrtk_refine/README.md) for requirements,
inputs, run instructions, outputs, and parameter details.

### Flanking linkage disequilibrium (LD)

Tests whether SNPs on the two sides of a target region show elevated linkage
disequilibrium compared with matched genomic backgrounds. The tools calculate
cross-flank block D′ and pairwise r², with empirical significance estimates
based on matched controls.

See the [flanking LD README](flanking_block_ld/README.md) for methods, inputs,
commands, and output descriptions.

### Structural-haplotype gene conversion

Searches for candidate gene-conversion events by comparing samples with a
representative reference assembly for each structural haplotype. It identifies
syntenic regions, remaps sequence windows to candidate donor loci, and reports
candidate events and supporting variant evidence.

See the [gene-conversion workflow guide](GENE_CONVERSION.md) for input formats,
run instructions, and interpretation of the event and variant outputs. The
pipeline entry point is
[`pgrtk_refine/scripts/gene_conversion/run_gene_conversion_pipeline.sh`](pgrtk_refine/scripts/gene_conversion/run_gene_conversion_pipeline.sh).

## How the workflows relate

PGR-TK refinement provides a consistent structural-haplotype representation.
Flanking LD analysis tests population-level association across regions around a
target. Gene-conversion analysis investigates sequence exchange among loci
within structural haplotypes. Each workflow has its own inputs and assumptions;
use the linked guide for the workflow you plan to run.

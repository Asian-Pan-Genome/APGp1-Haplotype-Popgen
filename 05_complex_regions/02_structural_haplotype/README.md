# Structural haplotype analysis pipelines

This repository contains workflows for characterizing structural
haplotypes and their flanking LD.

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

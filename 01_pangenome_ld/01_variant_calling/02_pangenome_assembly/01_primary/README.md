# Primary graph-derived variants

The primary callset provides the graph-decomposed alleles used as the baseline for the full-decomposition comparison. Preserve the original graph/bubble identifiers so that records produced by vcfwave can be traced to their source alleles.

Inputs are the CHM13-anchored graph-derived VCFs and matching sample metadata. Downstream filtering and diploid conversion are described in the [pangenome workflow](../README.md). Primary graph-construction and calling commands are not bundled in this folder; the comparison starts from prepared callsets.

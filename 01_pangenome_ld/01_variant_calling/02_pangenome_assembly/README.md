# Pangenome variant processing

The study integrates 536 sampled haplotypes from 268 diploid individuals in a Minigraph-Cactus graph anchored on T2T-CHM13v2.0. Auxiliary reference assemblies used in graph construction are distinct from those sampled haplotypes.

Graph bubbles are decomposed into sequence-resolved alleles, redundant records are collapsed and haploid paths are converted into a standard phased diploid VCF. Full vcfwave decomposition further resolves nucleotide differences embedded in complex alleles; it changes record representation without discovering additional sequence.

`01.variant_filter.sh`, `hap2dip.py` and `subset_unrelated.sh` support filtering, genotype conversion and cohort selection. `variant_stats.sh` summarizes the resulting callsets, and `SVAN.sh` supports sequence-based SV annotation. Upstream decomposition/collapse uses the [VCF preparation](https://github.com/eblerjana/genotyping-pipelines/tree/main/prepare-vcf-MC) and [bubble-collapsing](https://github.com/Han-Cao/collapse-bubble/tree/pangenie-pipeline) workflows.

**Inputs:** CHM13-anchored graph VCFs, reference FASTA, masks and analysis-specific sample lists. **Outputs:** Normalized, filtered phased VCFs with recalculated allele statistics and SV annotations. Set data paths in the scripts before use. See [full decomposition](02_vcfwave_full_decomposition/README.md) for the added-record analysis.

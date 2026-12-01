# Linkage disequilibrium and haplotype structure

These workflows test how assembly-derived variants change inferred linkage patterns, using analysis-specific unrelated sample sets and matched coordinates/masks.

[LD decay](01_ld_decay/README.md) compares SNP linkage with physical distance. [Haplotype-block analysis](02_haploblock/README.md) compares SNP-only, SNP–indel and full callsets, with [repeat-mask sensitivity](02_haploblock/repeat_sensitivity/README.md) assessing dependence on repeat-associated markers. [SV-centric linkage](03_sv_centric_linkage/README.md) measures how well nearby small variants tag common SVs and links those variants to GWAS/QTL annotations.

Inputs are phased autosomal VCFs, unrelated-sample lists and genomic masks. Outputs include LD summaries, block intervals, mask-aware coverage comparisons and SV tagging tables. Gabriel/PLINK population-wide blocks and local HaploBlocker segments answer different questions and are reported separately. A block spanning a masked centromere reflects linkage between its informative flanks; masked bases are excluded from coverage.

# LD and haplotype structure

Compare linkage disequilibrium in assembly-derived and short-read callsets, from population LD decay to haplotype blocks and SV tagging.

Analyses use autosomal variants on T2T-CHM13v2.0 and population subsets of the 258 unrelated individuals. Each comparison uses matched samples, variant filters and genomic masks; the workflow below specifies its MAF threshold.

| Workflow | Analysis |
| --- | --- |
| [LD decay](01_ld_decay/README.md) | Compare LD as a function of distance within populations. |
| [Haplotype blocks](02_haploblock/README.md) | Infer PLINK blocks, examine local haplotypes and assess repeat-mask sensitivity. |
| [SV-centric linkage](03_sv_centric_linkage/README.md) | Measure small-variant tagging of SVs and connect linked markers to functional annotations. |

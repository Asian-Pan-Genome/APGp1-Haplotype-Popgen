# LD decay across populations

Compare the decline of SNP linkage with physical distance in assembly-derived and statistically phased short-read callsets. Use the same unrelated individuals and genomic intervals for paired callset comparisons.

The study uses PopLDdecay v3.43 with autosomal biallelic SNPs at MAF ≥0.01 and a primary maximum distance of 100 kb. The supplied wrappers calculate population/chromosome summaries and generate comparison plots.

**Inputs:** Phased VCFs, population sample lists and configured output paths. **Outputs:** Distance-binned LD statistics and decay plots. Additional plotting/classification helpers support the related LD and haplotype-block analyses.

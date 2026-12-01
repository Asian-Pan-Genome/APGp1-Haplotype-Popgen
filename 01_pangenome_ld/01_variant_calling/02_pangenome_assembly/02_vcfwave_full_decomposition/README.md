# Full decomposition of pangenome variants

Complex graph alleles can contain several SNPs or indels within a single replacement-like record. Full decomposition with vcfwave resolves those embedded differences into normalized records while retaining their relationship to the source allele.

The analysis compares the primary and fully decomposed callsets using matching samples and exact CHROM/POS/REF/ALT alleles. Added records are then stratified by variant class, allele frequency and GIAB sequence context, and related to the size of their source graph alleles.

**Inputs:** Prepared primary and fully decomposed VCFs, source-allele IDs and CHM13 genomic masks. **Outputs:** Added/shared variant sets and summaries of frequency, context and source-allele size. The [added-variant module](vcfwave_added_variants/README.md) contains the comparison scripts.

An increase in record count reflects resolution of variation already represented in the assemblies, rather than an independent round of variant discovery.

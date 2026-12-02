# Variants added by full vcfwave decomposition

This analysis describes which variant records become explicit after complex pangenome alleles are fully decomposed.

1) First, exact allele matching separates vcfwave-added records from records shared with the primary callset.
2) Their frequency distributions and overlap with GIAB accessibility, repeat and duplication annotations then describe where the added records occur.
3) Finally, source-allele IDs connect decomposition yield with the size of the original graph allele.

**Inputs:** Primary and fully decomposed autosomal VCFs, the source VCF and GIAB v3.6 CHM13 masks. Resource URLs are recorded in `giab_v3.6_sources.tsv`.

Set paths in a copy of `config.example.sh`, then run `bash cmd all config.sh` from this directory. Outputs include comparison VCFs, frequency/context tables and source-size plots. Genomic annotation categories can overlap. The added records resolve existing assembly sequence differences and do not represent new sequence discovery.

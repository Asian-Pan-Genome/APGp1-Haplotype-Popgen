# Ancestral and derived allele inference

This workflow orients biallelic SNPs and SVs for selection analyses on T2T-CHM13v2.0 coordinates.

For SNPs, use the CHM13-native human–chimpanzee ancestral sequence and exclude ambiguous bases. For SVs, lift 5-kb flanks to chimpanzee, bonobo and gorilla, retaining unique same-chromosome mappings. Compare the human reference/alternative sequences with the outgroup homologues using MUSCLE; require concordant support from at least two outgroups. Ambiguous or discordant SVs remain indeterminate.

The [inference helpers](01_inference/README.md) operate on prepared sequences and alignment summaries. [Preprocessing](02_preprocessing/README.md) describes allele/genotype orientation and preparation of the selection VCFs.

**Inputs:** Reference/ancestral FASTAs, outgroup genomes and chains, biallelic variants and flanking intervals. **Outputs:** Per-variant ancestry assignments and VCFs with REF ancestral and ALT derived. Preserve stable variant IDs when alleles are swapped.

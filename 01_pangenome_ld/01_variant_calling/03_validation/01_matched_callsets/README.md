# Matched-callset comparisons

Compare normalized autosomal biallelic variants in the same APGp1 individuals and matching callable intervals. Exact CHROM/POS/REF/ALT matching with `bcftools isec -c none` defines shared alleles and variants private to either callset.

Use the same genomic masks and sample subset when comparing allele frequencies, heterozygous counts and frequency spectra. Outputs should retain the allele IDs, private/shared status and genomic context needed for downstream HiFi assessment.

This folder documents the matched comparison in the revised study; a dedicated comparison workflow is not yet included here.

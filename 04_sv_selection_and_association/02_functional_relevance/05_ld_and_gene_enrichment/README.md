# Candidate linkage and gene enrichment

Use the final SV candidates to summarize strong linkage with GWAS Catalog and GTEx v10 variants and to annotate genes within ±100 kb of each focal SV. Harmonize coordinates and allele identities before intersecting the resources.

LD evidence uses r² >0.8. Candidate-linked genes are evaluated for GO and KEGG enrichment using KOBAS-i, retaining the tested gene set and background definition.

Inputs are final candidate IDs, LD tables and gene/GWAS/QTL annotations. Outputs are linkage, nearby-gene and pathway tables. This folder documents the revised analysis; its dedicated enrichment scripts are not yet included. Nearby-gene and linked-association annotations are used for functional prioritization.

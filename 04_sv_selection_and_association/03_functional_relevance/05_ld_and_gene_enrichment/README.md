# LD tagging and gene enrichment

Annotate linked functional evidence and nearby genes for the final378 candidates (Supplementary Tables 16–17).

## Inputs and study settings

Use final candidate IDs, GWAS Catalog release 4 September 2025, GTEx v10 QTLs lifted to CHM13v2.0, genotype-based LD and gene coordinates on the same reference.

## Analysis

Identify candidate SVs with r² >0.8 to GWAS/QTL variants. Annotate genes within ±100 kb of each candidate and use KOBAS-i for GO/KEGG enrichment, preserving the tested gene universe and duplicate-gene handling. The revised accessible-region analysis includes 344 candidates, of which 240 have strong LD to known GWAS/QTL variants.

## Outputs

Candidate–tagging-variant pairs, candidate–gene annotations and enrichment results with the actual background and multiple-testing statistics.

## Available files

| Entry | Role |
| --- | --- |
| [../../../01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/README.md](../../../01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/README.md) | Shared LD and functional-tagging scripts |

## Availability

Shared LD scripts are linked above. This directory contains no finalized candidate-specific gene-enrichment driver or frozen background gene list.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

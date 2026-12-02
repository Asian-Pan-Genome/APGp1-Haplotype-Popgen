# SV linkage to nearby small variants

Quantify how well small variants tag common SVs, with in-block/out-of-block and easy/difficult-region comparisons (Fig. 1e–f; Supplementary Figs. 9–10; Supplementary Table 6).

## Inputs and study settings

Use unrelated samples, biallelic SVs at MAF ≥ 0.01, nearby biallelic variants shorter than 50 bp, PLINK blocks and GIAB CHM13v2.0 v3.6 stratifications. GWAS Catalog uses the 4 September 2025 release and QTLs use GTEx v10, lifted to CHM13v2.0.

## Analysis

Calculate pairwise r² using PLINK v1.90b7.2 within 50-, 100-, 250-, 500- and 1,000-kb windows. Summarize the maximum eligible r² for each SV and retain eligibility/pair counts. Strong tagging uses r² > 0.8; weak tagging uses maximum r² ≤ 0.4. An ECDF counts each eligible SV once within each window/stratum, rather than counting every SNP–SV pair.

## Outputs

Per-SV maximum r², block membership, genomic stratum and linked functional annotations. The revised genome-wide summary has 61,651 common SVs, of which 35,184 show r² > 0.8 with a small variant within ±1 Mb.

## Available files

| Entry | Role |
| --- | --- |
| [03.cal_LD_site.sh](03.cal_LD_site.sh) | Pairwise LD; arguments are chromosome and window size in kb |
| [04.get_orphan.linked.sv.sh](04.get_orphan.linked.sv.sh) | Classify SV linkage |
| [05.sv.linkage.stat.sh](05.sv.linkage.stat.sh) | Summarize linkage |
| [09.sv.tagged.short.var.qtl.sh](09.sv.tagged.short.var.qtl.sh) | QTL tagging |
| [09.sv.tagged.short.var.gwas.sh](09.sv.tagged.short.var.gwas.sh) | GWAS tagging |
| [10.sv.tagged.short.var.summary.sh](10.sv.tagged.short.var.summary.sh) | Functional-tagging summary |

## Availability

Existing LD and annotation scripts are included. The revised ECDF plotting entry and final per-SV plot inputs are not included in this directory. Set each script’s study paths before use.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

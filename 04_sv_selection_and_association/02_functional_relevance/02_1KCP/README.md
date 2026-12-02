# Published 1KCP SV–expression associations

Match candidate SVs to 1KCP and summarize published peripheral-blood cis-eQTL evidence (Fig. 4c; Supplementary Tables 18–19). This study reuses summary statistics and does not remap expression data.

## Inputs and study settings

Use the final378 VCF, GRCh38-lifted and alternative representations, the [1KCP SV resource](https://yanglab.westlake.edu.cn/resources/1kcp/variant/1kcp.sv.vcf.gz), chromosome-level nominal summaries `1kcp.eqtl.chr*.summary.gz`, and the authors’ significant-association table. The original eQTL analysis used 1,101 unrelated participants, tensorQTL v1.0.9, a ±1-Mb cis window, age, sex, 60 PEER factors, 20 genotype PCs and assembly method.

The final S18 workbook has **257 distinct 1KCP matched records corresponding to 256 distinct APGp1 candidate IDs**. One APGp1 ID maps to two 1KCP IDs. Preserve this one-to-many map; 257 is a resource-record count, not the number of unique APGp1 candidates.

## Analysis

Combine Truvari-concordant matches with alternative representations reviewed using SV lengths and breakpoint offsets <100 bp. Retrieve statistics by exact 1KCP ID. A nominal association has P <0.05 without an effect-size cutoff. A significant cis-eVariant requires eGene q <0.05 **and** pair P below the gene-specific `pval_nominal_threshold`; nominal P alone is insufficient.

S18 contains 177 nominally associated records, representing 177 unique APGp1 candidates; S19 contains 137 significant SV–gene records across 76 unique candidates. The reported 68.9% is 177/257 resource records, whereas the significant fraction is 76/177 = 42.9%. Count unique APGp1 IDs for candidate-level summaries and retain all SV–gene pairs for pair-level plots.

For enrichment, sample 10,000 random sets without replacement from non-candidate 1KCP SVs with nominal P <0.05, matching the 177-candidate nominal set size. Count significant eVariants and use `(b + 1)/10001`; the reported background fraction is 29.4% and empirical P is 3 × 10⁻⁴.

## Outputs

Candidate↔1KCP ID map with representation evidence; nominal/significant candidate summaries and full pair-level P, beta, standard error and gene thresholds. Volcano plots use beta versus −log10(P), distinguishing nominal from gene-threshold/FDR significance.

## Available files

| Entry | Role |
| --- | --- |
| [01.benchmark_lifted_svs_against_1kcp.sh](01.benchmark_lifted_svs_against_1kcp.sh) | Truvari comparison |
| [02.get_alternatively_represented_svs.sh](02.get_alternatively_represented_svs.sh) | Alternative-representation matching |
| [03.extract_overlapping_sv_eqtls.sh](03.extract_overlapping_sv_eqtls.sh) | Existing extraction of matched summaries |

## Availability

The existing scripts cover matching and extraction. The last extraction step selects one top-ranked association per resource SV; it does not retain all pairs or implement the final gene-specific significance/enrichment analysis. No finalized enrichment or volcano-plot script is bundled here.

## Interpretation

A cis-eQTL association prioritizes linked regulatory candidates and does not identify the causal variant within an LD block.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

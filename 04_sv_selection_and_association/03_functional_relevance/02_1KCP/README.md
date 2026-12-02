# 1KCP SV–expression associations

Match APGp1 candidate SVs to 1KCP and assess their expression associations using published peripheral-blood cis-eQTL summary statistics. Data and the original eQTL analysis are described in the [1KCP study](https://doi.org/10.1038/s41586-026-10315-y) and [data portal](https://yanglab.westlake.edu.cn/1kcp).

## Workflow

| Script | Analysis |
| --- | --- |
| [01.benchmark_lifted_svs_against_1kcp.sh](01.benchmark_lifted_svs_against_1kcp.sh) | Match GRCh38-lifted candidate SVs to the 1KCP catalogue using Truvari. |
| [02.get_alternatively_represented_svs.sh](02.get_alternatively_represented_svs.sh) | Identify additional potential matches with nearby breakpoints and alternative SV representations for review. |
| [03.extract_overlapping_sv_eqtls.sh](03.extract_overlapping_sv_eqtls.sh) | Retrieve matched eQTL records and summarize the strongest association for each SV. |
| [04.sv_enrichment.py](04.sv_enrichment.py) | Compare significant cis-eVariant proportions between nominally associated candidate and non-candidate SVs. |

## Inputs

Matching uses the final 378 candidate SVs lifted to GRCh38, alternative representations, and the [1KCP SV catalogue](https://yanglab.westlake.edu.cn/resources/1kcp/variant/1kcp.sv.vcf.gz). Preserve one-to-many APGp1-to-1KCP matches: the published mapping contains 257 1KCP records for 256 APGp1 candidates. The enrichment script counts **unique 1KCP variant IDs**.

Prepare three local files for enrichment; paths can be edited at the top of `04.sv_enrichment.py`.

| Default filename | Contents |
| --- | --- |
| `1kcp.eqtl.autosome.summary.true.SV.tsv` | Full autosomal SV–gene nominal summary, including candidate and non-candidate SVs; headerless, with the first 14 columns in the published order shown in the script. |
| `1kcp.assembly_v6.eqtl.SV.txt` | Headered tensorQTL table with `phenotype_id`, `variant_id`, `pval_nominal`, `pval_nominal_threshold` and `qval`. |
| `256.candidate.id.txt` | Matched candidate **1KCP IDs** in the first column, without a header. |

The representative-association table from step 03 summarizes candidates. Enrichment instead uses the full nominal summary to define both candidate and background sets.

## Run

Matching and extraction require Bash, Truvari, bcftools, bedtools and standard Unix utilities. Enrichment requires Python 3 with pandas, NumPy and SciPy.

Run from the directory containing the input files, or set their paths in the script:

```bash
python /path/to/02_1KCP/04.sv_enrichment.py
```

## Enrichment and outputs

A nominally associated SV has at least one SV–gene pair with P < 0.05, without an effect-size cutoff. A significant cis-eVariant has at least one pair with **eGene q < 0.05 and P below the gene-specific `pval_nominal_threshold`**.

Within the nominally associated set, compare the proportion of significant eVariants in candidates with that in non-candidates. Sample 10,000 background sets of the same size without replacement (seed 12345). The empirical P value is `(b + 1) / 10001`, where `b` counts random sets with at least as many significant eVariants as observed. One-sided Fisher exact and hypergeometric P values are also reported.

Six TSVs are written to the working directory: the enrichment summary (`1kcp_evariant_enrichment.summary.V5_p005_only.tsv`), candidate and background status tables, nominal and significant candidate SV–gene pairs, and randomization results. Pair tables retain all qualifying associations.

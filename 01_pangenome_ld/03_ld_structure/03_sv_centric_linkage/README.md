# SV linkage to nearby small variants

Measure how well nearby small variants tag common SVs and summarize their links to expression QTLs and GWAS variants.

## Inputs

Autosomal PLINK datasets from unrelated samples, a focal-SV list (`sv.site.dir.txt`), block intervals and genomic stratifications on CHM13v2.0. The study considers biallelic SVs at MAF ≥ 0.01 and nearby biallelic variants shorter than 50 bp. Functional annotations use GTEx v10 and the 4 September 2025 GWAS Catalog release, lifted to the same coordinates.

## Workflow

| Entry | Analysis |
| --- | --- |
| [03.cal_LD_site.sh](03.cal_LD_site.sh) | Calculate PLINK pairwise r² around each focal SV; arguments are chromosome and window size in kb. |
| [04.get_orphan.linked.sv.sh](04.get_orphan.linked.sv.sh) | Inspect SVs with exactly one high-LD partner. |
| [05.sv.linkage.stat.sh](05.sv.linkage.stat.sh), `06.*` and `07.*` | Prepare linkage summaries and compare SV groups. |
| [08.sv.linkage.short.sh](08.sv.linkage.short.sh) | Count linked short variants. |
| [QTL](09.sv.tagged.short.var.qtl.sh), [GWAS](09.sv.tagged.short.var.gwas.sh) and [summary](10.sv.tagged.short.var.summary.sh) | Retrieve and summarize annotations of linked markers. |

Compare 50-, 100-, 250-, 500- and 1,000-kb windows using consistent sample, mask and marker filters. Set paths and window labels consistently across the existing helpers.

## Outputs

Pairwise LD tables, per-SV linkage summaries and linked functional annotations. Use each SV's maximum eligible r² for tagging summaries: strong tagging is r² > 0.8 and weak tagging is maximum r² ≤ 0.4. Count each eligible SV once per window and genomic stratum when summarizing the distribution.

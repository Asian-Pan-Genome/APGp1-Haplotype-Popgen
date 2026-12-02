# Recombination Landscape Analysis

This directory compares population-level recombination maps and examines rate variation associated with segmental duplications (SDs) and inversions. The sections below bring together the revised study methods, inputs and outputs; linked notebooks contain the existing analyses.

## Overview

Analyses use T2T-CHM13v2.0 coordinates. The CHA maps were inferred from unphased genotypes in 99 unrelated APGp1 individuals. Match map units, accessibility masks, population labels and genomic resolution before comparing rates.

### 1. Recombination-Map Comparisons and Hotspots

Compare assembly-derived, short-read-derived and published CHM13-native 1KGP maps across resolutions. Sample 1,000 coordinates per autosome for Spearman comparisons, excluding inaccessible positions and rates exceeding 1,000 times the corresponding mean in either map.

Define hotspots as spans with rates >10 times the chromosome mean. For overlap analysis, use non-overlapping 1-kb bins and classify a bin as a hotspot when any span exceeds that threshold. Assess motif overlap using 1,000 block-wise shuffles within 100-kb blocks to preserve local motif density.

**Outputs:** Correlations by map pair and scale, hotspot intervals/overlap tables and motif-enrichment null distributions.

Existing notebooks: [map correlations](01_correlation.ipynb), [hotspot overlap](02_hotspot_overlap.ipynb) and [PRDM9 motif enrichment](03_prdm_hotspot_enrichment.ipynb).

### 2. Cluster-Aware SD Copy-Pair Analysis

Compare recombination rates between fixed SD copies using CHM13 annotations, fixed panSD calls (AF = 1), MAFFT-verified alignments and SD-cluster labels. Analyze all eligible pairs and the length ≥10-kb subset separately, retaining segment lengths and Jukes–Cantor distances.

Estimate partial Spearman correlations controlling for length and Jukes–Cantor distance, separately for interchromosomal and intrachromosomal pairs. Because copies can participate in multiple pairs, resample whole SD clusters in 9,999 bootstrap replicates, recalculating ranks and covariate adjustment each time.

Generate 9,999 genomic-control datasets using one feasible uniformly sampled integer translation per cluster per chromosome. The two-sided reference P value is `(b + 1)/10000`, where b counts control absolute correlations at least as large as observed.

**Outputs:** Pair/cluster counts, adjusted correlations, cluster-bootstrap 95% intervals and genomic-reference P values. The revised all-pair estimate is ρ = 0.164 for 4,762 pairs in 2,070 clusters.

The [SD copy comparison](04_sd_divergence.ipynb) and [controlled SD notebook](07_sd_analysis_controlled.ipynb) contain earlier analyses. The finalized cluster-aware implementation and its study input tables are not included.

### 3. Inversion Recombination Controls

Compare rates within common inversions against covariate-matched non-inverted segments and nearby flanks. Inputs include the companion APGp1 inversion callset, CHA frequencies, recombination/accessibility maps, GC/repeat annotations and chromosome-arm positions.

The rate analysis includes 94 inversions with length ≥1 kb and MAF ≥0.1. Manual validation uses a separate ≥10-kb cutoff.

For each inversion, sample 3,000 equal-length accessible segments on the same chromosome and select 20 non-overlapping controls with the smallest Mahalanobis distance in GC content, repeat content and arm position. Compare the inversion rate with the geometric mean of control rates.

Local baselines use equal-length windows at offsets of 10, 20 or 50 kb beyond each breakpoint, shifted outward by 5 kb if they overlap another inversion. Test per-inversion log ratios with a one-sided paired Wilcoxon test and report Hodges–Lehmann rate ratios with 95% confidence intervals derived by inverting the test.

**Outputs:** Inversion rates, control membership and pooled rate ratios. The revised matched-control estimate is 0.56 (95% CI 0.44–0.73); local-flank ratios are 0.65–0.69.

Existing notebooks: [earlier inversion comparison](05_inversion.ipynb) and [covariate-controlled analysis](06_inversion_recombination_controlled.ipynb). A finalized wrapper and frozen inversion/control tables are not included.

### 4. Inversion Recurrence Sensitivity

Use the same 94 inversions and primary controls, retaining haplotype-based recurrence labels independently of recombination rates. The revised analysis classifies 33 inversions as recurrent and 61 as non-recurrent following Porubsky et al. (2022).

Summarize the same Hodges–Lehmann ratios and 95% intervals within each stratum, keeping the covariate-matched and 20-kb-offset local baselines separate.

| Baseline | Recurrent | Non-recurrent |
| --- | ---: | ---: |
| Covariate-matched segments | 0.34 | 0.75 |
| Local flanks, 20-kb offset | 0.68 | 0.63 |

**Outputs:** Recurrence labels and stratified rate-ratio summaries. The finalized stratification executable and study input tables are not included.

## Inputs, Outputs and Availability

Provide coordinate-matched rate maps, annotations, sample/population definitions and the relevant SD/inversion tables. Configure local paths in the notebooks before use. Outputs are comparison tables, control/null summaries and figures.

The seven linked notebooks are the available analyses. Finalized wrappers and frozen map/mask manifests are not supplied in the documentation subdirectories; the earlier SD notebooks do not implement the final cluster-aware procedure.

Interpret these results as LD-based population-rate comparisons. SD sequence features, recurrence and breakpoint architecture are observational associations, and the two inversion baselines capture different aspects of genomic context. Individual meiotic crossover events and causal mechanisms are separate questions.

## Software

The notebooks use Jupyter/Python with numpy, pandas, scipy, matplotlib, pingouin, pysam, statsmodels and pybedtools; the latter also requires BEDtools.

Methods follow the revised manuscript, response and supplementary information (28 November 2026). See [study resources and access](../../README.md#data-access).

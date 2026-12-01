# Calibrated support and final candidate assembly

The paper retains candidates from the nominated empirical outliers when the same statistic has both site and regional demographic P <0.05. The final union uses PBS, XP-EHH, XP-nSL and iHH12 and contains 378 SVs. Support from at least two statistics is a separate summary, not the inclusion threshold.

Empirical upper-tail probabilities use a plus-one correction and retain the matching criteria/control counts. Final FDR is estimated from observed and ten-null discovery counts under the identical procedure; site-level q values are a different output.

The supplied [observed-data rescreen](revised_observed_v1/README.md) reranks the complete eligible background across five statistics, including nSL. It is a supplementary difference check and does not itself export the paper's final set or estimate FDR.

**Inputs:** Complete observed scores, frozen matching configurations and neutral site/regional pairs, detailed in `INPUTS.md`. **Outputs:** Per-statistic support, combined candidates, counts and frozen rules. The original pair builders, final four-statistic exporter and replicate-count aggregation still need to be supplied for a complete rerun.

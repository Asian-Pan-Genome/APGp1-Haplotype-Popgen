# Demographic calibration

These workflows generate neutral expectations for the SV selection scans. The assembly analysis uses a demographic model fitted to CHA, OTH and AFR; PBS and haplotype-based simulations share the supplied frozen model. The PanGenie CHB/CEU/YRI analysis uses a separate model and null distribution.

The paper's final set contains 378 SVs supported by PBS, XP-EHH, XP-nSL or iHH12. The recorded selection flow is 511 initial candidates, 412 after demographic calibration, and 378 after removing 34 nSL-only candidates.

The available code covers model fitting, neutral simulation, score processing and supplementary observed-data rescreening. The paired site/region table builders, final four-statistic exporter and ten-replicate discovery-count FDR workflow remain to be added. This upload has not rerun the final 378 analysis.

`SOURCE_FILE_MAP.tsv` records each supplied file and its repository location.

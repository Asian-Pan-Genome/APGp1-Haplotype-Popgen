# Demographic calibration of SV selection

This workflow tests whether the nominated SV signals exceed neutral expectations under population history. The paper's selection flow is 511 initial empirical outliers, 412 with demographic support, and 378 after removing 34 nSL-only candidates.

PBS, XP-EHH, XP-nSL and iHH12 define the final set. The same statistic must satisfy both site and regional P <0.05, and at least one statistic must support inclusion. The plug-in FDR is the mean discovery count across ten neutral replicates divided by the observed count under identical rules. The reported union FDR is 0.39; 120 candidates have support from at least two statistics.

[Neutral-model workflows](01_null_model/README.md) provide fitting and simulation code. [Calibration and assembly](02_calibration_and_fdr/README.md) describes the final rules and the supplied supplementary rescreen. The paired-score builders, final four-statistic exporter and replicate-count FDR aggregation remain to be added. `SOURCE_FILE_MAP.tsv` records the uploaded source files.

# Calibration and candidate assembly

The formal goal is to reproduce the paper's 378 SV candidates using PBS, XP-EHH, XP-nSL and iHH12. Candidate support requires site and region demographic P < 0.05 from the same statistic. Support from at least one statistic defines inclusion; support from two or more is a separate summary.

The code currently supplied here is a supplementary observed-data rescreen. It ranks the complete eligible SV and window backgrounds, applies demographic calibration, and reports candidate counts and support across five statistics, including nSL. Historical candidate lists are annotations rather than restrictions on discovery.

Run it using the configuration, complete observed scores and demographic site/region pairs described in `INPUTS.md`. Outputs include per-statistic results, candidate tables, counts and frozen selection rules.

This rescreen does not estimate FDR or export the paper's final four-statistic set. The final exporter and the ten-replicate discovery-count FDR workflow remain to be added; their outputs are not included in this upload.

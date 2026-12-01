# Four-statistic SV selection scan

Nominate linked SV candidates using allele-frequency differentiation and haplotype statistics (Fig. 4a–b; Supplementary Tables 14–15).

## Inputs and study settings

Assembly discovery uses CHA/OTH/AFR = 99/40/49 diploid individuals. PBS population order is CHA, OTH, AFR; XP statistics compare CHA with AFR; iHH12 is within CHA. Use polarized biallelic variants with MAF ≥0.05 and the stringent selection mask. selscan is v2.0.0 and norm is v1.3.0.

## Analysis

The final discovery set uses **PBS, XP-EHH, XP-nSL and iHH12**. Signed positive XP scores support CHA. nSL is retained only as a historical/diagnostic analysis.

Nominate observed outliers using the upper tails of focal-site and regional statistics. Regional PBS is the maximum from overlapping 100-SNP windows with 50-SNP steps. For haplotype statistics, regional evidence is the fraction of markers with normalized score ≥2 in the same non-overlapping 100-kb interval after removing the focal SV, requiring at least ten remaining markers. These scan markers can include SNPs and SVs.

Calibrate site and region scores separately under the demographic model. Candidate support requires both demographic P values <0.05 for the same statistic. The formal 378-SV list is the union of four-statistic support; 120 SVs have support from at least two statistics. Mean-score Manhattan tracks are visualizations and do not replace the regional-tail-fraction test.

## Outputs

Site/window scores and per-statistic empirical probabilities, followed by final support labels and candidate IDs. Candidate filtering and plug-in FDR are documented in the demographic-calibration directory.

## Available files

| Entry | Role |
| --- | --- |
| [01_PBS/README.md](01_PBS/README.md) | Site and window PBS |
| [03_iHH12/README.md](03_iHH12/README.md) | Within-CHA haplotype homozygosity |
| [04_XP-nSL/README.md](04_XP-nSL/README.md) | Cross-population XP-nSL |
| [05_XP-EHH/README.md](05_XP-EHH/README.md) | Cross-population XP-EHH |
| [02_nSL/README.md](02_nSL/README.md) | Historical nSL diagnostic |
| [../03_demographic_calibration/README.md](../03_demographic_calibration/README.md) | Neutral simulation, calibration and FDR |

## Availability

Individual statistic scripts are included. The supplementary observed-data rescreen is distinct from an end-to-end reconstruction of the frozen final 378-SV list; see the calibration README.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).

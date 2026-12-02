# Four-statistic SV selection scan

Nominate linked SV candidates using allele-frequency differentiation and haplotype statistics.

## Inputs and Analysis

Assembly discovery uses CHA/OTH/AFR = 99/40/49 diploid individuals. PBS population order is CHA, OTH, AFR; XP statistics compare CHA with AFR; iHH12 is within CHA. Use polarized biallelic variants with MAF ≥0.05 and the stringent genomic mask (pm151b-v3).

The final discovery set uses **PBS, XP-EHH, XP-nSL and iHH12**. Signed positive XP scores support CHA.

Nominate observed outliers using the upper tails of focal-site and regional statistics.

Regional PBS is the maximum from overlapping 100-SNP windows with 50-SNP steps.

For haplotype statistics, regional evidence is the fraction of markers with normalized score ≥2 in the same non-overlapping 100-kb interval after removing the focal SV, requiring at least ten remaining markers.

Calibrate site and region scores separately under the demographic model (see [02_demographic_calibration](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/04_sv_selection_and_association/02_demographic_calibration)). Candidate support requires both demographic P values <0.05 for the same statistic.

## Outputs

Site/window scores and per-statistic empirical probabilities, followed by final support labels and candidate IDs.

## Workflow & Available files

| Analysis | Contents |
| --- | --- |
| [01_PBS/README.md](01_PBS/README.md) | Site and window PBS |
| [03_iHH12/README.md](03_iHH12/README.md) | Within-CHA haplotype homozygosity |
| [04_XP-nSL/README.md](04_XP-nSL/README.md) | Cross-population XP-nSL |
| [05_XP-EHH/README.md](05_XP-EHH/README.md) | Cross-population XP-EHH |
| [../03_demographic_calibration/README.md](../03_demographic_calibration/README.md) | Neutral simulation, calibration and FDR |

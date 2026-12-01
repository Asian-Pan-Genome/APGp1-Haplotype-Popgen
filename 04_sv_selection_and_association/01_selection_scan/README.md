# SV-centered selection scans

The discovery scan uses 99 unrelated CHA individuals, 40 OTH and 49 AFR individuals on CHM13 coordinates. Common biallelic SVs are evaluated with PBS, signed XP-EHH, XP-nSL and iHH12 after polarization and stringent accessibility filtering.

PBS measures focal-population frequency differentiation. XP statistics compare CHA with AFR; iHH12 summarizes haplotype homozygosity within CHA. Scores and local evidence nominate empirical outliers, followed by demographic calibration. The final 378 candidates require site and regional P <0.05 for the same statistic, with support from at least one of the four statistics.

**Inputs:** Prepared phased/polarized VCFs, sample lists and genetic maps. **Outputs:** Site scores, normalized haplotype statistics and regional score summaries for [calibration](../03_demographic_calibration/README.md). nSL scripts remain for diagnostics but do not contribute to the final candidates. Native plotting/window summaries are distinct from the final leave-focal-out regional calibration.

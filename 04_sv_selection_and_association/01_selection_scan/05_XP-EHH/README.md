# Cross-population XP-EHH

XP-EHH compares extended haplotype homozygosity in CHA and AFR. Match marker identities and ordering between populations, and retain CHA as the focal population so that positive scores have a consistent direction.

The supplied scripts assign genetic positions, run selscan and normalize scores across autosomes. Final regional evidence is the fraction of remaining markers with normalized score ≥2 in the same 100-kb interval after removing the focal SV; at least ten markers must remain.

**Inputs:** Phased CHA/AFR VCFs and the matching genetic map. **Outputs:** Raw/normalized XP-EHH scores and native window summaries. Final support requires both site and regional demographic P <0.05 under the [calibration procedure](../../03_demographic_calibration/README.md).

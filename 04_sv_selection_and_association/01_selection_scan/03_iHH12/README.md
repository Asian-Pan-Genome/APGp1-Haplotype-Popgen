# Within-population haplotype homozygosity

iHH12 summarizes extended haplotype homozygosity in the focal CHA population. The supplied scripts prepare genetic positions, calculate scores with selscan and normalize across autosomes.

For the final candidate analysis, regional evidence is the fraction of remaining normalized markers with score ≥2 in the same non-overlapping 100-kb interval after removing the focal SV; at least ten markers must remain. Both SV and regional demographic P values must be <0.05 for iHH12 support.

**Inputs:** Phased CHA variants and a matching genetic map. **Outputs:** Raw and normalized site scores and native window summaries. Final paired regional scores and their input requirements are described in [calibration](../../03_demographic_calibration/02_calibration_and_fdr/README.md).

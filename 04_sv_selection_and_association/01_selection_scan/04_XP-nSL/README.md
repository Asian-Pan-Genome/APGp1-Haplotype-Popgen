# Cross-population XP-nSL

XP-nSL compares haplotype lengths in CHA and AFR. Preserve the focal/reference order so positive normalized scores support the CHA population, and use identical marker coordinates and allele ordering in both populations.

The supplied workflow prepares VCFs, runs selscan and normalizes across autosomes. Final regional evidence uses the fraction of scores ≥2 among remaining markers in the focal SV's 100-kb interval after focal removal, with at least ten markers.

**Inputs:** Matched phased CHA/AFR variants. **Outputs:** Raw/normalized XP-nSL scores and regional diagnostics. Candidate support requires demographic site and regional P <0.05 for XP-nSL itself, using the [calibration workflow](../../03_demographic_calibration/README.md).

# Population branch statistic

PBS tests frequency differentiation on the focal CHA branch using population order CHA, OTH and AFR. Site-level SV scores are complemented by regional evidence from 100-SNP windows with a 50-SNP step.

The final regional score is the maximum PBS among windows overlapping the SV. Neutral regional calibration treats the focal proxy separately from its surrounding markers.

**Inputs:** Population-specific sample lists and prepared SNP/SV VCFs. **Outputs:** Per-site and regional PBScan tables from the supplied wrappers. Keep population order and allele-frequency definitions consistent with the [demographic model](../../03_demographic_calibration/README.md), then apply calibrated site and regional P-value criteria together.

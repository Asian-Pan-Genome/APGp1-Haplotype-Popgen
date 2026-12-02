# Demographic calibration of SV selection

This workflow tests whether the nominated SV signals exceed neutral expectations under population history.

PBS, XP-EHH, XP-nSL and iHH12 define the final set. The same statistic must satisfy both site and regional P <0.05, and at least one statistic must support inclusion.

The plug-in FDR is the mean discovery count across ten neutral replicates divided by the observed count under identical rules.

[Neutral-model workflows](01_null_model/README.md) provide fitting and simulation code.

[Calibration and assembly](02_calibration_and_fdr/README.md) describes the final rules and the supplied supplementary rescreen.

# Demographic calibration of SV selection

Compare observed selection signals with neutral expectations under population history.

| Workflow | Analysis |
| --- | --- |
| [Neutral models and simulations](01_null_model/README.md) | Fit or reuse population-history models and generate neutral PBS and haplotype-statistic scores. |
| [Calibration and candidate definition](02_calibration_and_fdr/README.md) | Match neutral controls, rescreen observed scores and define candidate support and set-level FDR. |

PBS, XP-EHH, XP-nSL and iHH12 define the study's final candidate set. Inclusion requires site and regional demographic P < 0.05 for the same statistic, with support from at least one statistic.

Estimate plug-in FDR as the mean discovery count across ten neutral replicates divided by the observed count under identical discovery rules. Model fitting, neutral-score generation and discovery-count calibration are separate stages.

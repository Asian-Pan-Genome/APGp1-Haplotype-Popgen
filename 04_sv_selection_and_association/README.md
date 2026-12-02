# SV selection and association

This directory contains scripts and workflows for identifying **linked SV candidates** on positively selected haplotypes, supported by PBS, XP-EHH, XP-nSL, or iHH12 following observed-tail nomination and demographic calibration.

Discovery uses 99 CHA, 49 AFR and 40 other non-EAS/AFR individuals. Require site and region demographic P <0.05 for the same statistic. Support from at least one of the four statistics defines a candidate.

The plug-in FDR is the average neutral discovery count across ten replicates divided by the observed count under identical criteria.

| Workflow | Contents |
| --- | --- |
| [Ancestral orientation](00_sv_allele_polorization/README.md) | Ape sequence comparisons and phase-preserving preprocessing |
| [Selection scan](01_selection_scan/README.md) | Site and regional evidence from four statistics |
| [Demographic calibration](03_demographic_calibration/README.md) | Frozen model, neutral simulations, empirical P values and FDR |
| [Independent replication](04_independent_replication/README.md) | 1kGP CHB/CEU/YRI analysis: 248 testable and 132 replicated candidates |
| [Short-read recovery](05_candidate_genotypability/README.md) | 331 genotypable and 47 unrecovered candidates under the tested panel |
| [Functional relevance](02_functional_relevance/README.md) | SV matching, LD, expression and phenotype associations |

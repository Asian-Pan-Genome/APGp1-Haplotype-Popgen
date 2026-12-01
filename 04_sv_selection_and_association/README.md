# SV selection and association

The revised discovery set contains **378 linked SV candidates**, supported by PBS, XP-EHH, XP-nSL or iHH12 after observed-tail nomination and demographic calibration. nSL is retained for historical/diagnostic comparisons and is excluded from final candidate support.

| Workflow | Contents |
| --- | --- |
| [Ancestral orientation](00_sv_allele_polorization/README.md) | Ape sequence comparisons and phase-preserving preprocessing |
| [Selection scan](01_selection_scan/README.md) | Site and regional evidence from four statistics |
| [Demographic calibration](03_demographic_calibration/README.md) | Frozen model, neutral simulations, empirical P values and FDR |
| [Independent replication](04_independent_replication/README.md) | CHB/CEU/YRI analysis: 248 testable and 132 replicated candidates |
| [Short-read recovery](05_candidate_genotypability/README.md) | 331 genotypable and 47 unrecovered candidates under the tested panel |
| [Functional relevance](02_functional_relevance/README.md) | External SV matching, LD, expression and phenotype associations |

## Candidate definition

Discovery uses 99 CHA, 40 OTH and 49 AFR individuals. Require site and region demographic P <0.05 for the same statistic. Support from at least one of the four statistics defines candidate membership; support from at least two is a separate 120-SV subset. The historical count sequence is 511 → 412 → 378 after removing 34 nSL-only candidates.

The plug-in FDR is the average neutral discovery count across ten replicates divided by the observed count under identical criteria. The revised reported union estimate is 0.39; the ≥2-statistic estimate is 0.35. These values describe candidate sets, not per-variant q values. Partially correlated statistics are not independent validation.

The 378 candidates comprise 134 insertions/deletions, 207 transposable elements and 37 tandem-repeat/duplication-related rearrangements. Prioritized SVs can be linked to selection acting elsewhere on the haplotype. Associations and predicted regulatory effects do not establish causality.

## Implementation scope

Statistic-specific scripts, the frozen demographic model, PBS/haplotype simulation modules and a supplementary observed-data rescreen are included. The rescreen includes five statistics and is not the frozen final378 reconstruction or a complete ten-replicate FDR replay. Where final study-specific code or tables were not supplied, the linked README documents the reported methods and availability.

Coordinates use T2T-CHM13v2.0 for discovery and resource-specific liftover/allele maps for external comparisons. Use stable candidate IDs to distinguish candidates from multiple external representations. See the [main README](../README.md#data-access) for data access.

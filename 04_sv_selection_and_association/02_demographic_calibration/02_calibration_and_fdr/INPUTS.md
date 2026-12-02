# Input tables

Use the original study-run configuration and calibration parameter YAML to preserve the matching settings and score definitions. Neither is included.

| Input | Expected content |
| --- | --- |
| Base config.yaml | output, selscan_work, calibration, calibration_parameters and pbs_observed paths. |
| Calibration parameter YAML | Original demographic matching settings; PBS assembly_window_glob locates full w100s50 windows unless overridden. |
| Haplotype all_sites tables | Complete normalized SNP and SV (or SV-surrogate) markers: CHROM, POS, norm_score, focal_MAF, is_SV; ref_MAF for XP statistics. |
| PBS site and window tables | Complete PBS SV (or surrogate) site scores and full regional background; site matching bins may be supplied in paired query scores. |
| Paired query scores (observed_pairs) | CHROM, POS, T_site, T_region_frac; maf_bin and r_bin for PBS, focal_MAF and region_n for haplotype statistics, plus ref_MAF for XP statistics. |
| Paired neutral reference scores (null_pairs) | T_site, T_region_frac and the corresponding matching fields. |

For observed data, the default paths follow the original calibration directory layout. For neutral data, specify complete replicate-specific query scores and background tables using [neutral_replicate.example.yaml](revised_observed_v1/neutral_replicate.example.yaml). Each replicate needs a separate result_dir. Use a base configuration without the optional master and original fields to avoid annotating neutral variants with historical observed candidates.

The entry point does not generate missing neutral tables, construct reference pools or align separately simulated statistics. Supply the reference pools used by the original FDR analysis; the wrapper does not assume pooled or leave-one-replicate-out calibration. Regional marker-count strata follow the existing script's query-pair-based quantiles. If the original FDR analysis used fixed observed strata or observed score cutoffs instead of within-replicate ranks, the supplied rescreen is not an exact substitute.

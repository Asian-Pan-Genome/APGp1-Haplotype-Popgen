# Inputs for the supplementary rescreen

Use the configuration from the run that produced the paired demographic tables. The source package does not include that run's root `config.yaml` or the YAML referenced by its `calibration_parameters` field. Preserve their matching settings and score definitions.

| Input | Expected content |
| --- | --- |
| Root `config.yaml` | `output`, `selscan_work`, `calibration`, `calibration_parameters` and `pbs_observed` paths. |
| `calibration_parameters` YAML | The original demographic matching settings; PBS `assembly_window_glob` locates full w100s50 window tables unless overridden. |
| `selscan_work/assembly/observed/<stat>/<stat>.all_sites.tsv.gz` | Complete normalized observed markers for xpehh, xpnsl, nsl and ihh12. |
| `pbs_observed` and PBS window tables | Full observed PBS scores and regional scores. |
| `calibration/demographic/assembly/<stat>/observed.sv_pairs.tsv.gz` | Observed SV site and region scores. |
| `calibration/demographic/assembly/pbs/null.paired.tsv.gz` | Neutral PBS site/region pairs. |
| `calibration/demographic/assembly/<stat>/null.sv_pairs.tsv.gz` | Neutral pairs for each haplotype statistic. |

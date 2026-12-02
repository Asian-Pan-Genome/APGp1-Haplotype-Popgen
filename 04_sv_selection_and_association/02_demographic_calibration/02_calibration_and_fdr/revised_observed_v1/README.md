# Observed-score rescreen

Reassess candidate nomination using complete eligible observed SV and window backgrounds, together with existing paired demographic null scores.

## Inputs

Supply the runtime configuration and observed/null tables specified in [INPUTS.md](../INPUTS.md). Set the paths and thresholds in [config.yaml](config.yaml), including its `base_config` and calibration settings. Python requires NumPy, pandas and PyYAML; use `REVISED_CONDA_ACTIVATE` or an active environment with `REVISED_NO_CONDA=1`.

## Workflow

1. Check input paths, columns and chromosome coverage with [12_revised_observed_preflight.sh](../run/12_revised_observed_preflight.sh).
2. Process PBS, XP-EHH, XP-nSL, nSL and iHH12 using [12_revised_observed_stat.sh](../run/12_revised_observed_stat.sh). Rebuild observed ranks, remove focal SVs from haplotype windows and apply the configured demographic matching.
3. Combine statistic-specific results with [13_revised_observed_merge.sh](../run/13_revised_observed_merge.sh). [SLURM_commands.sh](SLURM_commands.sh) gives the corresponding job sequence.

Run the wrappers from `02_calibration_and_fdr`. Nomination requires both site and regional top-5% ranks and both demographic P < 0.05. Inclusive-tail ranks keep tied scores together. Existing candidate lists supply annotations rather than define the testing background.

## Outputs

Per-statistic SV tables, candidate lists, candidate counts and recorded selection rules under `result_dir`. These five-statistic observed-data results can be compared with the study's four-statistic set; neutral-score generation and discovery-count FDR are separate stages.

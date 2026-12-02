# Shared score calibration

Rank eligible SV site and regional scores and calculate demographic empirical P values for PBS, XP-EHH, XP-nSL, nSL and iHH12. The same Python script processes observed and neutral datasets.

## Inputs

Use the tables described in [INPUTS.md](../INPUTS.md). Set paths in [observed.example.yaml](observed.example.yaml) and the original base and calibration YAML files, or set REVISED_CONFIG to a local copy. Python requires NumPy, pandas and PyYAML. Set REVISED_CONDA_ACTIVATE or activate the environment and set REVISED_NO_CONDA=1.

## Observed data

Run from 02_calibration_and_fdr:

```bash
bash run/01_check_observed_inputs.sh
for stat in pbs xpehh xpnsl nsl ihh12; do
    bash run/02_calibrate_observed.sh "$stat"
done
bash run/03_merge_observed_candidates.sh
```

For Slurm, use [submit_observed_slurm.sh](submit_observed_slurm.sh).

## Neutral replicates

Copy [neutral_replicate.example.yaml](neutral_replicate.example.yaml) for each replicate. Set the complete query score tables, regional backgrounds, paired reference pools and separate output directory. Preserve the observed discovery settings.

```bash
for rep in {01..10}; do
    bash run/04_calibrate_neutral_replicate.sh "configs/rep${rep}.yaml"
done
```

Each invocation calls calibrate_scores.py with --task all. It uses the same score construction, inclusive upper-tail ranking, focal-SV exclusion, matching and P-value rules as the observed rescreen.

## Outputs

Each dataset produces candidate_counts.tsv, per-statistic SV tables, window scores and candidate lists under result_dir. Compare the same statistic and stage across datasets to estimate plug-in FDR: mean of ten neutral counts / observed count. This is the five-statistic rescreen, not the final four-statistic candidate procedure. The neutral interface requires the original replicate inputs and has not been validated on the study's HPC data.

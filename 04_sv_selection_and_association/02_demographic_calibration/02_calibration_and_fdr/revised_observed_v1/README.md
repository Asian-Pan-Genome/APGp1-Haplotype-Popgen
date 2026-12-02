# Shared score calibration

Rank eligible SV site and regional scores and calculate demographic empirical P values for PBS, XP-EHH, XP-nSL, nSL and iHH12. The same Python script processes observed and neutral datasets.

## Inputs

Use the tables described in [INPUTS.md](../INPUTS.md). Configure paths in [config.yaml](config.yaml) and the original base and calibration YAML files. Python requires NumPy, pandas and PyYAML. Set REVISED_CONDA_ACTIVATE or activate the environment and set REVISED_NO_CONDA=1.

## Observed data

Run from 02_calibration_and_fdr:

```bash
bash run/12_revised_observed_preflight.sh
for stat in pbs xpehh xpnsl nsl ihh12; do
    bash run/12_revised_observed_stat.sh "$stat"
done
bash run/13_revised_observed_merge.sh
```

For Slurm, use [SLURM_commands.sh](SLURM_commands.sh).

## Neutral replicates

Copy [neutral_replicate.example.yaml](neutral_replicate.example.yaml) for each replicate. Set the complete query score tables, regional backgrounds, paired reference pools and separate output directory. Preserve the observed discovery settings.

```bash
for rep in {01..10}; do
    bash run/14_neutral_replicate.sh "configs/rep${rep}.yaml"
done
```

Each invocation calls revise_observed.py with --task all. It uses the same score construction, inclusive upper-tail ranking, focal-SV exclusion, matching and P-value rules as the observed rescreen.

## Outputs

Each dataset produces candidate_counts.tsv, per-statistic SV tables, window scores and candidate lists under result_dir. Compare the same statistic and stage across datasets to estimate plug-in FDR: mean of ten neutral counts / observed count. This is the five-statistic rescreen, not the final four-statistic candidate procedure. The neutral interface requires the original replicate inputs and has not been validated on the study's HPC data.

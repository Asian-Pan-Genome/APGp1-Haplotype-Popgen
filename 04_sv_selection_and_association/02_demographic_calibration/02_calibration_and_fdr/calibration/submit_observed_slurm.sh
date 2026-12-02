#!/usr/bin/env bash
# Submit observed calibration jobs from 02_calibration_and_fdr.
set -euo pipefail
mkdir -p log

# Fast input-path/schema check; no simulations and no job submission here.
bash run/01_check_observed_inputs.sh > log/01_check_observed_inputs.log 2>&1

# Five independent, single-CPU jobs. i=1..5 means PBS, XP-EHH, XP-nSL, nSL, iHH12.
observed_stat_jobs=()
for i in {1..5}; do
    observed_job=$(sbatch --parsable -J observed.$i -N 1 --ntasks=1 --cpus-per-task=1 \
        -p "${REVISED_PARTITION:-your_partition}" --mem=16G -t 04:00:00 \
        -o log/observed.$i.%j.o -e log/observed.$i.%j.e \
        --wrap "bash run/02_calibrate_observed.sh $i")
    observed_stat_jobs+=("${observed_job%%;*}")
done

# Merge starts only after ALL five jobs succeed. No need to wait manually.
printf -v observed_dependency '%s:' "${observed_stat_jobs[@]}"
observed_dependency="${observed_dependency%:}"
sbatch -J observed.merge -N 1 --ntasks=1 --cpus-per-task=1 \
    -p "${REVISED_PARTITION:-your_partition}" --mem=8G -t 00:30:00 \
    --dependency="afterok:$observed_dependency" \
    -o log/observed.merge.%j.o -e log/observed.merge.%j.e \
    --wrap "bash run/03_merge_observed_candidates.sh"

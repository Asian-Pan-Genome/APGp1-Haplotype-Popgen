#!/usr/bin/env bash
# Run these commands from inside SV_joint_FDR_pipeline_v1 after extracting.
# You can paste the blocks directly into an interactive bash shell.
set -euo pipefail
mkdir -p log

# Fast input-path/schema check; no simulations and no job submission here.
bash run/12_revised_observed_preflight.sh > log/12_revised_observed.preflight.log 2>&1

# Five independent, single-CPU jobs. i=1..5 means PBS, XP-EHH, XP-nSL, nSL, iHH12.
revised_stat_jobs=()
for i in {1..5}; do
    revised_job=$(sbatch --parsable -J revised.obs.$i -N 1 --ntasks=1 --cpus-per-task=1 \
        -p "${REVISED_PARTITION:-your_partition}" --mem=16G -t 04:00:00 \
        -o log/revised.obs.$i.%j.o -e log/revised.obs.$i.%j.e \
        --wrap "bash run/12_revised_observed_stat.sh $i")
    revised_stat_jobs+=("${revised_job%%;*}")
done

# Merge starts only after ALL five jobs succeed. No need to wait manually.
printf -v revised_dependency '%s:' "${revised_stat_jobs[@]}"
revised_dependency="${revised_dependency%:}"
sbatch -J revised.obs.merge -N 1 --ntasks=1 --cpus-per-task=1 \
    -p "${REVISED_PARTITION:-your_partition}" --mem=8G -t 00:30:00 \
    --dependency="afterok:$revised_dependency" \
    -o log/revised.obs.merge.%j.o -e log/revised.obs.merge.%j.e \
    --wrap "bash run/13_revised_observed_merge.sh"

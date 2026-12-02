#!/usr/bin/env bash
#SBATCH --job-name=bcf_phase
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
set -euo pipefail
script_dir=${1:?absolute package directory}
outroot=${2:?absolute output root}
mode=${3:-strict}
mapfile -t children < <(awk 'NF {print $1}' "$script_dir/inputs/136_trio-01.sample.fam")
n=${#children[@]}
task=$((${SLURM_ARRAY_TASK_ID:?}-1))
chr=chr$((task/n+1))
sample=${children[$((task%n))]}
bash "$script_dir/01.ser_fer.sh" "$chr" "$sample" "$outroot" "$mode"
bash "$script_dir/02.discordance.sh" "$outroot/$mode/$chr/$sample"

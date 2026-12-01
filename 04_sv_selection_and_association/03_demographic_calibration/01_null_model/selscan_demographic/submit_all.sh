#!/usr/bin/env bash
#set -euo pipefail
set -e

HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"

# Run 00.preflight.sh manually before this submission so configuration errors fail fast.
mkdir -p "${WORK}/logs"

tpl_jid=$(sbatch --parsable -p "$PARTITION" -c 2 --mem=16G -J selTpl \
  -o "${WORK}/logs/01.templates.%j.o" -e "${WORK}/logs/01.templates.%j.e" \
  --wrap "bash '${HERE}/01.prepare_templates.sh'")
obs_jid=$(sbatch --parsable -p "$PARTITION" -c "$NORM_CPUS" --mem="$NORM_MEM" -J selObsNorm \
  --dependency=afterok:${tpl_jid} -o "${WORK}/logs/02.obsnorm.%j.o" -e "${WORK}/logs/02.obsnorm.%j.e" \
  --wrap "bash '${HERE}/02.normalize_observed.sh'")
echo "templates=$tpl_jid observed_norm=$obs_jid"

chr_expr='AUT=(chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22); chr=${AUT[$((SLURM_ARRAY_TASK_ID-1))]}'

for track in assembly pangenie_1kgp; do
  norm_jobs=()
  # --dependency=afterok:${tpl_jid}
  for rep in $(seq 1 "$N_REPS"); do
    sj=$(sbatch --parsable -p "$PARTITION" -c "$SIM_CPUS" --mem="$SIM_MEM" -J "sim.${track}.${rep}" \
       --array=1-22 \
      --dependency=afterok:${tpl_jid} \
+      -o "${WORK}/logs/03.${track}.r${rep}.%A_%a.o" -e "${WORK}/logs/03.${track}.r${rep}.%A_%a.e" \
      --wrap "${chr_expr}; bash '${HERE}/03.simulate_chr.sh' '${track}' '${rep}' \"\$chr\"")
    cj=$(sbatch --parsable -p "$PARTITION" -c "$SELSCAN_CPUS" --mem="$SELSCAN_MEM" -J "sels.${track}.${rep}" \
      --dependency=afterok:${sj} --array=1-22 \
      -o "${WORK}/logs/04.${track}.r${rep}.%A_%a.o" -e "${WORK}/logs/04.${track}.r${rep}.%A_%a.e" \
      --wrap "${chr_expr}; bash '${HERE}/04.run_selscan_chr.sh' '${track}' '${rep}' \"\$chr\"")
    nj=$(sbatch --parsable -p "$PARTITION" -c "$NORM_CPUS" --mem="$NORM_MEM" -J "norm.${track}.${rep}" \
      --dependency=afterok:${cj} -o "${WORK}/logs/05.${track}.r${rep}.%j.o" -e "${WORK}/logs/05.${track}.r${rep}.%j.e" \
      --wrap "bash '${HERE}/05.normalize_rep.sh' '${track}' '${rep}'")
    norm_jobs+=("$nj")
    echo "$track rep=$rep sim=$sj selscan=$cj norm=$nj"
  done
  deps=$(IFS=:; echo "${norm_jobs[*]}")
  mj=$(sbatch --parsable -p "$PARTITION" -c 2 --mem=32G -J "merge.${track}" \
    --dependency=afterok:${deps} -o "${WORK}/logs/06.${track}.%j.o" -e "${WORK}/logs/06.${track}.%j.e" \
    --wrap "bash '${HERE}/06.merge_null.sh' '${track}'")
  ej=$(sbatch --parsable -p "$PARTITION" -c 2 --mem=48G -J "emp.${track}" \
    --dependency=afterok:${mj}:${obs_jid} -o "${WORK}/logs/07.${track}.%j.o" -e "${WORK}/logs/07.${track}.%j.e" \
    --wrap "bash '${HERE}/07.empirical_p_q.sh' '${track}'")
  echo "$track merge=$mj empirical=$ej"
done

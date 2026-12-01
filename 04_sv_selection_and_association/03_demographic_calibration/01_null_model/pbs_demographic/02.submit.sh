#!/bin/bash

export MOMENTS_RESTARTS=50

START_IDX=20
END_IDX=49

j2=$(sbatch --parsable \
  -J ASMmom \
  -N 1 \
  --ntasks=1 \
  --cpus-per-task=4 \
  -p "${PARTITION}" \
  --mem=64G \
  --array=${START_IDX}-${END_IDX} \
  -e "${WORK}/log/02.%A_%a.e" \
  -o "${WORK}/log/02.%A_%a.o" \
  --wrap "bash ${HERE}/02.fit_assembly_moments.sh \${SLURM_ARRAY_TASK_ID}")


status=$?

echo

if [ $status -eq 0 ]; then
    echo "Steps all completed successfully."
    echo
    echo "finish!"
    echo
    echo $(date)
else
    echo "Step exited with error."
    echo
    echo "exit with error!!"
    echo
    echo $(date)
fi


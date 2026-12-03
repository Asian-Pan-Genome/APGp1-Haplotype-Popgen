#!/usr/bin/env bash
# Shared environment for observed and neutral calibration.
if [[ "${REVISED_NO_CONDA:-0}" != 1 ]]; then
    task_conda_activate="${REVISED_CONDA_ACTIVATE:-/path/to/conda/bin/activate}"
    task_conda_env="${REVISED_CONDA_ENV:-popgen}"
    if [[ ! -f "$task_conda_activate" ]]; then
        echo "Cannot find conda activation script: $task_conda_activate" >&2
        echo "Set REVISED_CONDA_ACTIVATE, or activate popgen and set REVISED_NO_CONDA=1." >&2
        exit 1
    fi
    set +u
    source "$task_conda_activate" "$task_conda_env"
    set -u
fi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
task_python="${REVISED_PYTHON:-python}"
task_settings="${REVISED_CONFIG:-$task_root/calibration/observed.example.yaml}"

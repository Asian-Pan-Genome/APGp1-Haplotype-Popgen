#!/usr/bin/env bash
#set -euo pipefail
set -e

activate_env() {
  local env_name="$1"
  if command -v conda >/dev/null 2>&1; then
    local base
    base="$(conda info --base 2>/dev/null || true)"
    if [[ -n "$base" && -f "$base/etc/profile.d/conda.sh" ]]; then
      # shellcheck disable=SC1090
      source "$base/etc/profile.d/conda.sh"
      conda activate "$env_name"
      return
    fi
  fi
  # Compatible with clusters where `source activate ENV` is already configured.
  # shellcheck disable=SC1091
  source activate "$env_name"
}

expand_chr_pattern() {
  local pat="$1" chr="$2"
  printf '%s\n' "${pat//\{chr\}/$chr}"
}

require_file() {
  [[ -s "$1" ]] || { echo "ERROR: missing/non-empty file: $1" >&2; exit 2; }
}

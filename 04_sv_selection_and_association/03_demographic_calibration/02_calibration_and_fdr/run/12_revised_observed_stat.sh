#!/usr/bin/env bash
set -euo pipefail
task_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
source "$task_root/revised_observed_v1/activate.sh"
case "${1:-}" in
    1|pbs) task_stat=pbs ;;
    2|xpehh) task_stat=xpehh ;;
    3|xpnsl) task_stat=xpnsl ;;
    4|nsl) task_stat=nsl ;;
    5|ihh12) task_stat=ihh12 ;;
    *) echo "Usage: bash run/12_revised_observed_stat.sh {1..5|pbs|xpehh|xpnsl|nsl|ihh12}" >&2; exit 2 ;;
esac
exec "$task_python" "$task_root/revised_observed_v1/revise_observed.py" --config "$task_settings" --task stat --stat "$task_stat"

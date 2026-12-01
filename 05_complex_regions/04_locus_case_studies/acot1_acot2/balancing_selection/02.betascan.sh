#!/usr/bin/env bash
set -euo pipefail
chr=${1:?Usage: bash 02.betascan.sh chrN [unfolded|folded]}
scan=${2:-unfolded}
: "${BETASCAN:?Set BETASCAN to the path of BetaScan.py}"
THETA=0.0008
case "$scan" in
  unfolded) flags=() ;;
  folded) flags=(-fold) ;;
  *) echo "Unknown scan: $scan" >&2; exit 1 ;;
esac
mkdir -p "$scan"
python "$BETASCAN" -i "input/CHA.${chr}.derived.txt" \
  -w 5000 -p 2 -m 0.05 "${flags[@]}" -std -theta "$THETA" \
  -o "$scan/CHA.${chr}.beta1.txt"

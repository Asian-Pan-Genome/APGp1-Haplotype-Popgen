#!/usr/bin/env bash
#set -euo pipefail
set -e
track="$1"; rep="$2"
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"

rdir="${WORK}/${track}/null/rep$(printf '%03d' "$rep")"
ndir="${rdir}/normalized"
mkdir -p "$ndir"

norm_one () {
  local stat="$1" family="$2"
  local sd="$ndir/$stat"
  rm -rf "$sd"; mkdir -p "$sd/raw" "$sd/norm" "$sd/native_windows"
  for chr in $AUTOSOMES; do
    f="$rdir/$chr/scores/$stat/$chr.$stat.out"
    [[ -s "$f" ]] || { echo "ERROR missing $f" >&2; exit 2; }
    ln -sf "$f" "$sd/raw/$chr.$stat.out"
  done
  pushd "$sd/raw" >/dev/null
  case "$stat" in
    xpehh) "$NORM_BIN" --xpehh --files chr*.xpehh.out --bp-win ;;
    xpnsl) "$NORM_BIN" --xpnsl --files chr*.xpnsl.out --bp-win ;;
    nsl)   "$NORM_BIN" --nsl   --files chr*.nsl.out   --bp-win ;;
    ihh12) "$NORM_BIN" --ihh12 --files chr*.ihh12.out --bp-win ;;
  esac
  for chr in $AUTOSOMES; do
    case "$stat" in
      nsl) nf="${chr}.${stat}.out.${NORM_FREQ_BINS}bins.norm" ;;
      *)   nf="${chr}.${stat}.out.norm" ;;
    esac
    [[ -s "$nf" ]] || { echo "ERROR missing normalized $nf" >&2; exit 2; }
    cp -f "$nf" "$sd/norm/${chr}.${stat}.norm"
    wf="${nf}.$((WINDOW_BP/1000))kb.windows"
    if [[ -s "$wf" ]]; then cp -f "$wf" "$sd/native_windows/${chr}.${stat}.native.windows"; fi
  done
  popd >/dev/null

  if [[ "$family" == xp ]]; then
    meta="$rdir/{chr}/xp/marker_meta.tsv.gz"
  else
    meta="$rdir/{chr}/within/marker_meta.tsv.gz"
  fi
  python "${HERE}/scripts/collect_norm_v2.py" \
    --stat "$stat" --norm-glob "$sd/norm/chr*.${stat}.norm" --meta-pattern "$meta" \
    --recomb "$RECOMB_BEDGRAPH" --recomb-unit "$RECOMB_UNIT" \
    --window-bp "$WINDOW_BP" --min-window-snp "$WINDOW_MIN_SNP" --crit "$NORM_CRIT_VAL" \
    --rep "$rep" --out-prefix "$sd/$stat"
}

norm_one xpehh xp
norm_one xpnsl xp
norm_one nsl within
norm_one ihh12 within

python "${HERE}/scripts/join_null_common_v2.py" \
  --rep "$rep" --repdir "$rdir" --out "$ndir/joint.common_anchor.tsv.gz"
echo "finish!"
date

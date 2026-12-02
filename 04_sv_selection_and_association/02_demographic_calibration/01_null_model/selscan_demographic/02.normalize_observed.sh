#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${HERE}/lib.sh"
activate_env "${CONDA_ENV}"

stage_and_norm () {
  local track="$1" stat="$2" pattern="$3" family="$4"
  local od="${WORK}/${track}/observed/${stat}"
  rm -rf "$od"; mkdir -p "$od/raw" "$od/norm" "$od/native_windows"
  local files=()
  while IFS= read -r f; do files+=("$f"); done < <(compgen -G "$pattern" | sort -V)
  [[ ${#files[@]} -eq 22 ]] || { echo "ERROR $track $stat expected 22 raw files, found ${#files[@]} from $pattern" >&2; exit 2; }
  for f in "${files[@]}"; do
    chr=$(basename "$f" | grep -oE 'chr([1-9]|1[0-9]|2[0-2])' | head -1)
    ln -sf "$f" "$od/raw/${chr}.${stat}.out"
  done

  pushd "$od/raw" >/dev/null
  # EXACTLY reproduce the user's observed normalization commands.
  case "$stat" in
    xpehh) "$NORM_BIN" --xpehh --files chr*.xpehh.out --bp-win ;;
    xpnsl) "$NORM_BIN" --xpnsl --files chr*.xpnsl.out --bp-win ;;
    nsl)   "$NORM_BIN" --nsl   --files chr*.nsl.out   --bp-win ;;
    ihh12) "$NORM_BIN" --ihh12 --files chr*.ihh12.out --bp-win ;;
  esac
  # Copy standardized site-normalized files and retain native norm --bp-win outputs for QC.
  for chr in $AUTOSOMES; do
    case "$stat" in
      nsl) nf="${chr}.${stat}.out.${NORM_FREQ_BINS}bins.norm" ;;
      *)   nf="${chr}.${stat}.out.norm" ;;
    esac
    [[ -s "$nf" ]] || { echo "ERROR missing normalized file $od/raw/$nf" >&2; exit 2; }
    cp -f "$nf" "$od/norm/${chr}.${stat}.norm"
    wf="${nf}.$((WINDOW_BP/1000))kb.windows"
    if [[ -s "$wf" ]]; then cp -f "$wf" "$od/native_windows/${chr}.${stat}.native.windows"; fi
  done
  popd >/dev/null

  if [[ "$family" == xp ]]; then
    meta="${WORK}/templates/${track}/xp/{chr}.sites.tsv.gz"
  else
    meta="${WORK}/templates/${track}/within/{chr}.sites.tsv.gz"
  fi
  python "${HERE}/scripts/collect_norm_v2.py" \
    --stat "$stat" --norm-glob "$od/norm/chr*.${stat}.norm" --meta-pattern "$meta" \
    --recomb "$RECOMB_BEDGRAPH" --recomb-unit "$RECOMB_UNIT" \
    --window-bp "$WINDOW_BP" --min-window-snp "$WINDOW_MIN_SNP" --crit "$NORM_CRIT_VAL" \
    --out-prefix "$od/$stat"
}

stage_and_norm assembly xpehh "$ASM_RAW_XPEHH_GLOB" xp
stage_and_norm assembly xpnsl "$ASM_RAW_XPNSL_GLOB" xp
stage_and_norm assembly nsl   "$ASM_RAW_NSL_GLOB" within
stage_and_norm assembly ihh12 "$ASM_RAW_IHH12_GLOB" within

stage_and_norm pangenie_1kgp xpehh "$PG_RAW_XPEHH_GLOB" xp
stage_and_norm pangenie_1kgp xpnsl "$PG_RAW_XPNSL_GLOB" xp
stage_and_norm pangenie_1kgp nsl   "$PG_RAW_NSL_GLOB" within
stage_and_norm pangenie_1kgp ihh12 "$PG_RAW_IHH12_GLOB" within
echo "finish!"
date

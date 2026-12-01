#!/usr/bin/env bash
#set -euo pipefail
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
source "${HERE}/config.sh"
source "${CONDA_ACTIVATE}" "${CONDA_ENV}"

mkdir -p "${WORK}"/{log,samples}
mkdir -p "${WORK}/assembly"/{input,sfs,moments/fits,moments/best,observed,null,results}
mkdir -p "${WORK}/pangenie_1kgp"/{input,observed,null,results}

cp "${HERE}/samples/CHA.txt" "${WORK}/samples/CHA.txt"
cp "${HERE}/samples/AFR.txt" "${WORK}/samples/AFR.txt"
cp "${HERE}/samples/non_EAS_AFR.txt" "${WORK}/samples/non_EAS_AFR.txt"

ncha=$(grep -cv '^[[:space:]]*$' "${WORK}/samples/CHA.txt")
nafr=$(grep -cv '^[[:space:]]*$' "${WORK}/samples/AFR.txt")
noth=$(grep -cv '^[[:space:]]*$' "${WORK}/samples/non_EAS_AFR.txt")
[[ "${ncha}" -eq 99 ]] || { echo "CHA count !=99"; exit 1; }
[[ "${nafr}" -eq 49 ]] || { echo "AFR count !=49"; exit 1; }
[[ "${noth}" -eq 40 ]] || { echo "non_EAS_AFR count !=40"; exit 1; }

# Prepare standard 1KGP Phase-3 population lists (99 CEU, 103 CHB, 108 YRI).
if [[ ! -s "${KG_PANEL}" ]]; then
    echo "[INFO] ${KG_PANEL} absent; trying public 1000G Phase-3 panel download"
    wget -O "${WORK}/samples/integrated_call_samples_v3.20130502.ALL.panel" \
      "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
    PANEL="${WORK}/samples/integrated_call_samples_v3.20130502.ALL.panel"
else
    PANEL="${KG_PANEL}"
fi

awk 'NR>1 && $2=="CEU"{print $1}' "${PANEL}" > "${WORK}/samples/CEU.txt"
awk 'NR>1 && $2=="CHB"{print $1}' "${PANEL}" > "${WORK}/samples/CHB.txt"
awk 'NR>1 && $2=="YRI"{print $1}' "${PANEL}" > "${WORK}/samples/YRI.txt"

[[ $(wc -l < "${WORK}/samples/CEU.txt") -eq 99  ]] || { echo "CEU !=99"; exit 1; }
[[ $(wc -l < "${WORK}/samples/CHB.txt") -eq 103 ]] || { echo "CHB !=103"; exit 1; }
[[ $(wc -l < "${WORK}/samples/YRI.txt") -eq 108 ]] || { echo "YRI !=108"; exit 1; }

# Recombination track, converted to per-bp per-generation.
case "${RECOMB_UNIT}" in
  cM_Mb) mult="1e-8" ;;
  per_bp) mult="1" ;;
  *) echo "RECOMB_UNIT must be cM_Mb or per_bp"; exit 1 ;;
esac

zcat -f "${RECOMB_BEDGRAPH}" \
 | awk -v m="${mult}" 'BEGIN{OFS="\t"}
     !/^#/ && NF>=4 &&
     $1 ~ /^chr([1-9]|1[0-9]|2[0-2])$/ &&
     $2 ~ /^[0-9]+$/ &&
     $3 ~ /^[0-9]+$/ &&
     $4 ~ /^[0-9.eE+-]+$/ &&
     $4 >= 0 {
            print $1,$2,$3,$4*m
        }
    ' \
 | sort -k1,1V -k2,2n \
 | bgzip -c > "${WORK}/recomb.perbp.bed.gz"
tabix -f -p bed "${WORK}/recomb.perbp.bed.gz"

echo "Prepared exact sample sets:"
wc -l "${WORK}/samples/"{CHA,non_EAS_AFR,AFR,CHB,CEU,YRI}.txt

echo "finish!"
date

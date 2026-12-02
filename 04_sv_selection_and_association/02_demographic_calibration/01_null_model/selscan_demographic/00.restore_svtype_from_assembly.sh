#!/usr/bin/env bash
set -euo pipefail

###############################################################################
# 00.restore_svtype_from_assembly.sh
#
# Restore INFO/SVTYPE from the original assembly-derived VCFs into polarized
# PanGenie VCFs.
#
# Matching key:
#   CHROM + POS + REF + ALT
#
# To accommodate ancestral polarization, BOTH orientations are generated:
#   REF ALT SVTYPE
#   ALT REF SVTYPE
#
# IMPORTANT:
#   Restored SVTYPE represents the ORIGINAL assembly-defined SV class.
#   Therefore, after REF/ALT polarization, an original DEL may have ALT that
#   currently represents an insertion relative to the polarized REF.
#
#   In this pipeline SVTYPE should therefore only be used to identify records
#   as structural variants, not to reinterpret the direction of the polarized
#   ALT allele.
###############################################################################

############################
# 1. USER CONFIGURATION
############################

# ---------------------------------------------------------------------------
# Original assembly-derived VCF.
#
# MUST contain the exact sequence-resolved alleles used for PanGenie.
#
# Use {chr} as chromosome placeholder.
#
# EXAMPLE:
# ASM_PATTERN="/path/to/assembly_vcf/{chr}.assembly.vcf.gz"
#
# EDIT THIS:
# ---------------------------------------------------------------------------
ASM_PATTERN="/path/to/assembly/{chr}.assembly.svs.vcf.gz"


# ---------------------------------------------------------------------------
# Root containing the PanGenie VCFs that need SVTYPE restoration.
#
# For your current example:
# /path/to/pangenie_results
#
# It will recursively search below this directory.
# ---------------------------------------------------------------------------
TARGET_ROOT="/path/to/pangenie_results"


# ---------------------------------------------------------------------------
# Only process VCFs matching this filename expression.
#
# Current:
#   chr1.CHB.polar.panmask.maf5pct.vcf.gz
#
# "*.polar*.vcf.gz" will catch these files.
# ---------------------------------------------------------------------------
TARGET_NAME_GLOB="*.polar*.vcf.gz"


# Temporary annotation files and reports
WORKDIR="$(pwd)/restore_svtype_work"

# Number of threads used for compression/index operations
THREADS=4


# 0 = produce *.restoreSVTYPE.vcf.gz, do NOT overwrite original
# 1 = after successful QC, replace original VCF and save original as *.beforeSVTYPE.vcf.gz
INPLACE=0


############################
# 2. SOFTWARE CHECK
############################

command -v bcftools >/dev/null 2>&1 || {
    echo "[ERROR] bcftools not found" >&2
    exit 1
}

command -v bgzip >/dev/null 2>&1 || {
    echo "[ERROR] bgzip not found" >&2
    exit 1
}

command -v tabix >/dev/null 2>&1 || {
    echo "[ERROR] tabix not found" >&2
    exit 1
}

mkdir -p "${WORKDIR}"

REPORT="${WORKDIR}/restore_svtype.summary.tsv"

echo -e \
"CHR\tTARGET\tTOTAL_VARIANTS\tRESTORED_SVTYPE\tOUTPUT\tSTATUS" \
> "${REPORT}"


############################
# 3. HELPER
############################

get_asm_vcf () {

    local chr="$1"

    echo "${ASM_PATTERN//\{chr\}/${chr}}"
}


############################
# 4. LOOP THROUGH chr1-22
############################

for i in $(seq 1 22); do

    chr="chr${i}"

    echo
    echo "===================================================================="
    echo "[INFO] Processing ${chr}"
    echo "===================================================================="

    ASM="$(get_asm_vcf "${chr}")"

    if [[ ! -s "${ASM}" ]]; then
        echo "[ERROR] Assembly VCF not found:"
        echo "        ${ASM}"
        exit 1
    fi


    ###########################################################################
    # Check source SVTYPE header
    ###########################################################################

    HEADER="${WORKDIR}/${chr}.SVTYPE.header.txt"

    bcftools view -h "${ASM}" \
        | grep '^##INFO=<ID=SVTYPE,' \
        | head -n 1 \
        > "${HEADER}" || true

    if [[ ! -s "${HEADER}" ]]; then
        echo "[ERROR] INFO/SVTYPE header is absent from assembly VCF:"
        echo "        ${ASM}"
        exit 1
    fi

    echo "[INFO] Source SVTYPE header:"
    cat "${HEADER}"


    ###########################################################################
    # Create bidirectional allele annotation table
    #
    # Original:
    #   CHROM POS REF ALT SVTYPE
    #
    # Add:
    #   CHROM POS ALT REF SVTYPE
    #
    # Therefore polarized REF/ALT swaps still match.
    ###########################################################################

    ANNO="${WORKDIR}/${chr}.SVTYPE.both_orientation.tsv"
    ANNO_GZ="${ANNO}.gz"

    echo "[INFO] Building bidirectional allele/SVTYPE table..."

    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SVTYPE\n' \
        "${ASM}" \
    | awk '
        BEGIN {
            OFS="\t"
        }

        $5 != "." && $5 != "" {

            # Original assembly allele orientation
            print $1,$2,$3,$4,$5

            # REF/ALT-swapped orientation for polarized VCF
            print $1,$2,$4,$3,$5
        }
    ' \
    | LC_ALL=C sort \
        -k1,1 \
        -k2,2n \
        -k3,3 \
        -k4,4 \
        -k5,5 \
    | uniq \
    > "${ANNO}"


    N_ANNO=$(wc -l < "${ANNO}")

    echo "[INFO] ${chr}: annotation entries = ${N_ANNO}"

    if [[ "${N_ANNO}" -eq 0 ]]; then
        echo "[WARNING] No SVTYPE-containing records found in ${ASM}"
        continue
    fi


    ###########################################################################
    # Check for ambiguous allele keys
    #
    # Same CHROM/POS/REF/ALT should not map to two different SVTYPE values.
    ###########################################################################

    AMBIG="${WORKDIR}/${chr}.ambiguous_SVTYPE_keys.tsv"

    awk '
        BEGIN {
            OFS="\t"
        }

        {
            key=$1 FS $2 FS $3 FS $4

            if ((key in type) && type[key] != $5) {
                print $0, type[key]
            }

            type[key]=$5
        }
    ' "${ANNO}" > "${AMBIG}"


    N_AMBIG=$(wc -l < "${AMBIG}")

    if [[ "${N_AMBIG}" -gt 0 ]]; then

        echo "[ERROR] ${chr}: ambiguous allele keys detected:"
        echo "        ${N_AMBIG}"

        echo "[ERROR] Example:"
        head "${AMBIG}"

        echo
        echo "The same CHROM/POS/REF/ALT maps to multiple SVTYPE values."
        echo "Do not continue automatically."

        exit 1
    fi


    ###########################################################################
    # Compress/index annotation table
    ###########################################################################

    bgzip -@ "${THREADS}" -f "${ANNO}"

    tabix \
        -f \
        -s 1 \
        -b 2 \
        -e 2 \
        "${ANNO_GZ}"


    ###########################################################################
    # Find target VCFs for this chromosome
    ###########################################################################

    mapfile -t TARGETS < <(
        find "${TARGET_ROOT}" \
            -type f \
            -path "*/${chr}/*" \
            -name "${TARGET_NAME_GLOB}" \
            ! -name "*.restoreSVTYPE.vcf.gz" \
            ! -name "*.beforeSVTYPE.vcf.gz" \
            | sort
    )


    if [[ "${#TARGETS[@]}" -eq 0 ]]; then

        echo "[WARNING] No target VCFs found for ${chr}"

        continue
    fi

    echo "[INFO] Target VCF number: ${#TARGETS[@]}"


    ###########################################################################
    # Annotate each target VCF
    ###########################################################################

    for TARGET in "${TARGETS[@]}"; do

        echo
        echo "--------------------------------------------------------------------"
        echo "[TARGET]"
        echo "${TARGET}"
        echo "--------------------------------------------------------------------"


        #######################################################################
        # Basic VCF test
        #######################################################################

        if ! bcftools view -h "${TARGET}" >/dev/null 2>&1; then

            echo "[ERROR] Cannot read target VCF"

            echo -e \
"${chr}\t${TARGET}\tNA\tNA\tNA\tFAILED_INVALID_VCF" \
            >> "${REPORT}"

            continue
        fi


        #######################################################################
        # Count total records
        #######################################################################

        TOTAL=$(bcftools index -n "${TARGET}" 2>/dev/null || true)

        if [[ -z "${TOTAL}" ]]; then

            TOTAL=$(
                bcftools view -H "${TARGET}" \
                | wc -l
            )
        fi


        #######################################################################
        # Output filename
        #######################################################################

        OUT="${TARGET%.vcf.gz}.restoreSVTYPE.vcf.gz"


        #######################################################################
        # Does target already have INFO/SVTYPE declaration?
        #######################################################################

        if bcftools view -h "${TARGET}" \
            | grep -q '^##INFO=<ID=SVTYPE,'; then

            echo "[INFO] Target already contains SVTYPE header."
            echo "[INFO] Existing values will be updated where exact allele matches exist."

            bcftools annotate \
                --threads "${THREADS}" \
                -a "${ANNO_GZ}" \
                -c CHROM,POS,REF,ALT,INFO/SVTYPE \
                -Oz \
                -o "${OUT}" \
                "${TARGET}"

        else

            echo "[INFO] Target lacks SVTYPE header; adding assembly header."

            bcftools annotate \
                --threads "${THREADS}" \
                -a "${ANNO_GZ}" \
                -h "${HEADER}" \
                -c CHROM,POS,REF,ALT,INFO/SVTYPE \
                -Oz \
                -o "${OUT}" \
                "${TARGET}"
        fi


        bcftools index \
            --threads "${THREADS}" \
            -f \
            -t \
            "${OUT}"


        #######################################################################
        # QC 1: count restored SVTYPE
        #######################################################################

        RESTORED=$(
            bcftools query \
                -f '%INFO/SVTYPE\n' \
                "${OUT}" \
            | awk '
                $1 != "." && $1 != "" {
                    n++
                }

                END {
                    print n+0
                }
            '
        )


        echo "[QC] Total target variants : ${TOTAL}"
        echo "[QC] Restored SVTYPE       : ${RESTORED}"


        #######################################################################
        # QC 2: show several restored variants
        #######################################################################

        echo "[QC] Example restored variants:"

        bcftools query \
            -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/SVTYPE\n' \
            "${OUT}" \
        | awk '
            $5 != "." {
                print
                n++
                if (n==5) exit
            }
        ' || true


        #######################################################################
        # QC 3: output SVTYPE distribution
        #######################################################################

        echo "[QC] SVTYPE distribution:"

        bcftools query \
            -f '%INFO/SVTYPE\n' \
            "${OUT}" \
        | awk '
            $1 != "." && $1 != "" {
                count[$1]++
            }

            END {
                for (x in count)
                    print x, count[x]
            }
        ' \
        | sort || true


        #######################################################################
        # In-place replacement, optional
        #######################################################################

        FINAL="${OUT}"

        if [[ "${INPLACE}" -eq 1 ]]; then

            BACKUP="${TARGET%.vcf.gz}.beforeSVTYPE.vcf.gz"

            echo "[INFO] INPLACE=1"
            echo "[INFO] Backup:"
            echo "       ${BACKUP}"

            mv "${TARGET}" "${BACKUP}"

            if [[ -f "${TARGET}.tbi" ]]; then
                mv "${TARGET}.tbi" "${BACKUP}.tbi"
            fi

            mv "${OUT}" "${TARGET}"
            mv "${OUT}.tbi" "${TARGET}.tbi"

            FINAL="${TARGET}"

            echo "[INFO] Replaced original VCF."
        fi


        #######################################################################
        # Summary
        #######################################################################

        echo -e \
"${chr}\t${TARGET}\t${TOTAL}\t${RESTORED}\t${FINAL}\tOK" \
        >> "${REPORT}"

    done
done


###############################################################################
# 5. FINAL REPORT
###############################################################################

echo
echo "===================================================================="
echo "[DONE]"
echo "===================================================================="

echo "Summary:"
echo "${REPORT}"

echo

column -t -s $'\t' "${REPORT}" 2>/dev/null || cat "${REPORT}"

echo
echo "IMPORTANT:"
echo "Restored SVTYPE is the original assembly-defined SV class."
echo "After ancestral REF/ALT polarization, DEL/INS direction may be reversed."
echo "Use restored SVTYPE for SNP-vs-SV classification only unless direction"
echo "is explicitly reconstructed after polarization."
echo "finish!"
date

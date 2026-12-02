# Polarized selection inputs and phase preservation

Prepare allele-oriented SNP/SV inputs while preserving existing phased genotypes for selection scans.

## Inputs and study settings

Use the CHM13v2.0 phased callset, ancestral SNP/SV annotations, focal/reference sample lists and stringent Panmask pm151b-v3 selection mask. Formal SV scans use biallelic variants with MAF ≥0.05.

## Analysis

Record the ancestral/derived mapping for each exact allele. Keep allele recoding separate from statistical phasing. If an existing phasing tool fills missing information, audit whether any previously called genotype or phase was changed; a REF/ALT swap also requires coherent genotype and derived-allele recoding.

## Outputs

Polarized VCFs and site-level orientation/missingness audit. Keep original IDs and references so external-resource matching can recover alternative representations.

## Available files

| Entry | Role |
| --- | --- |
| [../../../01_pangenome_ld/02_phasing/vcf_cor.py](../../../01_pangenome_ld/02_phasing/vcf_cor.py) | Existing phase-correction helper; inspect its input assumptions before use |

## Availability

The shared phase-correction helper is linked above. No separate finalized preprocessing driver or genotype/phase audit is supplied in this directory.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

# Polarized selection inputs and phase preservation

Prepare allele-oriented SNP/SV inputs while preserving existing phased genotypes for selection scans.

## Inputs and Analysis

Use the CHM13v2.0 phased callset, ancestral SNP/SV annotations, focal/reference sample lists and other files (e.g., genomic accessibility). Formal SV scans use biallelic variants with MAF ≥0.05 (recommended).

## Outputs

Polarized VCFs.

## Available files

| Script | Contents |
| --- | --- |
| [vcf_cor.py](./vcf_cor.py) | phase-correction (pls check its input assumptions before use) |

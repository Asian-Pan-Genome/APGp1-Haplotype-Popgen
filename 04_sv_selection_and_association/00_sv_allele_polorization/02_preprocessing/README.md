# Polarized selection inputs and phase preservation

Prepare allele-oriented SNP/SV inputs while preserving existing phased genotypes for selection scans.

## Inputs and Analysis

Use the CHM13v2.0 phased callset, ancestral SNP/SV annotations, focal/reference sample lists and other files (e.g., genomic accessibility). Formal SV scans use biallelic variants with MAF ≥0.05 (recommended).

## Outputs

Polarized VCFs.

## Available files

| Entry | Role |
| --- | --- |
| [../../../01_pangenome_ld/02_phasing/vcf_cor.py](../../../01_pangenome_ld/02_phasing/vcf_cor.py) | Existing phase-correction helper; inspect its input assumptions before use |

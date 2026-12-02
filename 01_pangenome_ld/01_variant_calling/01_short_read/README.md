# Short-read small-variant calling

Generate GATK small-variant callsets for the 160 APGp1 individuals using GRCh38 and T2T-CHM13v2.0+HG002Y (Supplementary Methods).

## Inputs and study settings

Use paired-end 150-bp reads, fastp v0.23.4 (`-u 30 -q 20`) and 33× downsampled clean data. Align with BWA-MEM; call with GATK HaplotypeCaller v4.1.8.1. The supplementary method records BCFtools v1.16 for this original calling stage; later comparisons use their separately documented versions.

## Analysis

Prepare/index the reference, align reads, mark duplicates, perform BQSR/HaplotypeCaller, combine per-sample gVCFs, jointly genotype and apply SNP/indel VQSR using reference-compatible resources. Apply the reported postfilters for PASS status, spanning-deletion alleles, missingness, HWE, Mendelian errors and VQSLOD. HWE applies to autosomes/PAR, not haploid non-PAR sex chromosomes.

## Outputs

Per-sample alignments/gVCFs and cohort SNP/indel VCFs. Manta SV discovery and PanGenie SV genotyping are separate analyses documented under validation and genotyping.

## Available files

| Entry | Role |
| --- | --- |
| [scripts/00.prepare_reference.sh](scripts/00.prepare_reference.sh) | Reference preparation |
| [scripts/01.mapping.sh](scripts/01.mapping.sh) | BWA alignment |
| [scripts/02.postprocess_bam.sh](scripts/02.postprocess_bam.sh) | Alignment processing |
| [scripts/03.bqsr_haplotypecaller.sh](scripts/03.bqsr_haplotypecaller.sh) | BQSR and HaplotypeCaller |
| [scripts/04.combine_gvcf.sh](scripts/04.combine_gvcf.sh) | Combine gVCFs |
| [scripts/05.genotype_gvcf.sh](scripts/05.genotype_gvcf.sh) | Joint genotyping |
| [scripts/06.vqsr_snp.sh](scripts/06.vqsr_snp.sh) | SNP VQSR |
| [scripts/07.vqsr_indel.sh](scripts/07.vqsr_indel.sh) | Indel VQSR |

## Availability

Existing command scripts are included and read a shell configuration as their first argument. The referenced `hg38.config`/CHM13 configurations, cohort FASTQ manifest and large reference/training files are not supplied; create local path configurations from the variables read by each script. These scripts do not provide a complete raw-read QC/downsampling/postfilter orchestrator.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

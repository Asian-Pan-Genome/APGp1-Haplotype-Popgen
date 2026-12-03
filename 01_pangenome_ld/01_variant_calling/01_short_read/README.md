# Short-read small-variant calling and PanGenie-based SV genotyping

Generate GATK small-variant callsets, Manta SV callsets & PanGenie-genotyped SV callset for the 160 APGp1 individuals using T2T-CHM13v2.0+HG002Y.

## Inputs and Analysis

Use paired-end 150-bp reads, fastp v0.23.4 (`-u 30 -q 20`) and 33× downsampled clean data.
1) For small variants: Align with BWA-MEM; call with GATK HaplotypeCaller v4.1.8.1.
2) For Manta SV discovery: Align with BWA-MEM; call with Manta v1.16.
3) For PanGenie SV genotyping: QC-passed reads were genotyped with HPRCy1+HGSVC3 pangenome [download here](https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/scratch/2024_02_23_minigraph_cactus_hgsvc3_hprc/hgsvc3-hprc-2024-02-23-mc-chm13.vcf.gz).

## Outputs

Per-sample alignments/gVCFs and merged, cohort-level SNP/indel/SV VCFs.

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
| [scripts/08.manta_call.sh](scripts/08.manta_call.sh) | Manta calling |
| [see PanGenie part here](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/06_genotyping_panel/01_pangenie) | Genotyping pipeline |

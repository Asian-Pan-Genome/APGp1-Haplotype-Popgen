# Matched per-individual variant recovery

Compare heterozygous variants recovered by short-read calling, PanGenie and assembly-derived callsets in the same 160 APGp1 diploid individuals (Fig. 1a; Extended Data Fig. 2a).

## Inputs and study settings

Use autosomal, biallelic, high-quality records with complete genotype data within the same Panmask pm151a-v2 easy regions on T2T-CHM13v2.0. Compare GATK SNPs/indels, Manta SVs, HPRCy1+HGSVC3-panel PanGenie genotypes, primary Minigraph–Cactus calls and fully decomposed vcfwave calls. Count each diploid individual separately.

## Analysis

Manta was run per sample on sorted, indexed BWA-MEM BAMs using `configManta.py --bam ${BAM} --referenceFasta ${FASTA} --runDir ${DIR}`, followed by `runWorkflow.py -m local -j 16`, with other settings at defaults. Apply identical genomic and genotype filters before counting heterozygotes. Preserve variant-class and callset labels in the combined table.

## Outputs

Per-individual SNP, indel and SV counts; violin plots with every individual shown. A count difference can reflect discovery, representation or genotyping differences and is not a direct precision estimate.

## Availability

Documentation only. This directory contains no study-specific executable or final input tables. The analysis described here records the revised study method; it is not an executable workflow.

## Interpretation

Manta is a single-caller short-read comparison and provides a lower bound on short-read SV recovery. PanGenie tests recovery of panel-represented alleles; it is not de novo SV discovery.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../../README.md#data-access).

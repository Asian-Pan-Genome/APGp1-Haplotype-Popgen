# Short-read recovery of candidate SVs

Assess whether the final assembly-discovered candidates can be genotyped from short reads once represented in a reference panel.

## Inputs and Analysis

Use the final 378 candidate IDs and the short-read evaluation using the current [HPRCy1+HGSVC3 reference panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/scratch/2024_02_23_minigraph_cactus_hgsvc3_hprc/hgsvc3-hprc-2024-02-23-mc-chm13.vcf.gz). 

Compare with the separately generated gnomAD matching annotation.

## Outputs

A per-candidate recovery/status table and cross-tabulations with external-resource presence and independent-replication eligibility.

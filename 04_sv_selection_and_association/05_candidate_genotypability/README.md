# Short-read recovery of candidate SVs

Assess whether the final assembly-discovered candidates can be genotyped from short reads once represented in a reference panel.

## Inputs and study settings

Use the final 378 candidate IDs and the short-read evaluation using the current HPRCy1+HGSVC3 reference panel. Keep panel representation, genotype quality and recovered calls distinct; compare with the separately generated gnomAD matching annotation.

## Analysis

Join all statuses by stable candidate ID. The manuscript reports 331/378 candidates genotypable and 47/378 not genotypable under this analysis. The 209 candidates absent from gnomAD and the 248 candidates testable for independent replication describe different properties and cannot be substituted for these counts.

## Outputs

A per-candidate recovery/status table and cross-tabulations with external-resource presence and independent-replication eligibility.

## Availability

Documentation only. This directory contains no study-specific executable or final input tables. The analysis described here records the revised study method; it is not an executable workflow.

## Interpretation

Absence from a short-read discovery callset does not imply inability to genotype the allele with a pangenome panel. Recovery is conditional on the tested panel, data and quality filters.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).

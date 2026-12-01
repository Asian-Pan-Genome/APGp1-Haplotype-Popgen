# Representation-aware gnomAD SV matching

Determine whether final candidate SVs are represented in gnomAD SV v4.1 (Fig. 4b; Supplementary Table 14).

## Inputs and study settings

Use the final 378 sequence-resolved SVs, CHM13v2.0→GRCh38 chain, GRCh38 FASTA and gnomAD v4.1 SV sites. The study uses CrossMap v0.7.3 and Truvari v5.4.0 for this comparison.

## Analysis

Lift and benchmark original records, then swap REF/ALT and repeat the liftover/comparison to accommodate reference-dependent representations. Combine evidence by original candidate ID and manually inspect unmatched calls. Record failed liftover separately from a tested absence.

## Outputs

Per-candidate original/swapped matching evidence and final present/absent annotation. The manuscript reports 209/378 candidates absent from gnomAD.

## Available files

| Entry | Role |
| --- | --- |
| [sv_crossmap_and_benchmark_GnomAD.sh](sv_crossmap_and_benchmark_GnomAD.sh) | Existing liftover and dual-representation benchmark |

## Availability

Run the existing script with chain, GRCh38 FASTA, final candidate VCF and gnomAD VCF as its four positional arguments. The script’s example filename containing 511 is historical; supply the final378 input. Final manual adjudication remains a separate step.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

# Representation-aware gnomAD SV matching

Determine whether final candidate SVs are represented in gnomAD SV v4.1.

## Inputs

Use the final 378 sequence-resolved SVs, CHM13v2.0→GRCh38 chain, GRCh38 FASTA and gnomAD v4.1 SV sites. The study uses `CrossMap` (v0.7.3) and `Truvari` (v5.4.0) for this comparison.

## Analysis

Lift and benchmark original records, then swap REF/ALT and repeat the liftover/comparison to accommodate reference-dependent representations.

Combine evidence by original candidate ID and manually inspect unmatched calls.

## Outputs

Per-candidate original/swapped matching evidence and final present/absent annotation.

## Available files

| Script | Contents |
| --- | --- |
| [sv_crossmap_and_benchmark_GnomAD.sh](sv_crossmap_and_benchmark_GnomAD.sh) | Existing liftover and dual-representation benchmark |

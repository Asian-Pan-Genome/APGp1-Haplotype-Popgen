# SV point-encoding diagnostic

Record the response-only SINGER/CLUES2 diagnostic that tested the consequences of encoding an SV as a point variant.

## Inputs and study settings

The response describes 361 testable SV candidates with surrounding biallelic SNPs over ±1 Mb. This diagnostic set is separate from the final 378-SV discovery set.

## Analysis

Infer local ARGs using SINGER after recoding the focal SV as a SNP-like marker. Fit a three-epoch CLUES2 model with boundaries at 0, 200, 500 and 1,000 generations. Preserve derived-allele orientation and the tested-locus denominator.

## Outputs

The response reports positive-selection evidence at 343/361 loci and estimates s >0.01 in at least one epoch for 73.4% of positive regions. These biologically implausible frequencies motivated excluding this approach from formal candidate discovery.

## Availability

Documentation only. This directory contains no study-specific executable or final input tables. The analysis described here records the revised study method; it is not an executable workflow.

## Interpretation

This is a diagnostic of model misspecification. Its likelihood ratios or selection coefficients must not be substituted for the demographic-calibrated SV scan.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

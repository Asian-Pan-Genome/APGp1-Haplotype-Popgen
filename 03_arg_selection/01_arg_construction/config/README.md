# ARG configuration

Configure input resources and inference parameters for the existing ARG scripts.

## Inputs and study settings

`config.json` records paths, Ne, mutation rate, inference windows and generic MCMC settings. Supply the ancestral sequence, recombination maps, chain files and IGD/VCF inputs at the referenced locations.

## Analysis

Match each run to its actual cohort, mask and coordinate system. Do not use the generic `mcmc_samples` or `mcmc_thin` values as the sampling schedule for every HLA figure; the posterior summaries are documented in the balancing-selection README.

## Outputs

A resolved run configuration and corresponding inference logs.

## Available files

| Entry | Role |
| --- | --- |
| [config.json](config.json) | Existing configuration template |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

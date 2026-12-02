# Recombination profiles around PRDM9 motifs

Compare population-average recombination profiles around predicted PRDM9 A-type and B-preferred motifs (Fig. 2e; Supplementary Fig. 15).

## Inputs and study settings

Use CHM13v2.0 motif coordinates and assembly/SR maps, restricted to autosomal SR-accessible regions. FIMO v5.5.7 scans the canonical CCNCCNTNNCCNC motif and Human1–Human7 motifs at `--thresh 1e-4`. Human1–Human6 are aggregated as A-type motifs; Human7 is B-preferred.

## Analysis

Define each motif center by its interval midpoint. Sample rates across ±8 kb in 50-bp steps, normalize by the population-specific genome-wide mean and report mean ±1.96 s.e.m. across motif instances. Preserve separate assembly/SR and population profiles.

## Outputs

Motif-centered mean profiles and 95% intervals. The reported Human7 secondary enrichment is approximately 5 kb from the motif center.

## Available files

| Entry | Role |
| --- | --- |
| [01_recombination_decay_from_prdm.ipynb](01_recombination_decay_from_prdm.ipynb) | Existing profile construction and visualization |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

## Interpretation

These profiles come from population-average maps. They are not carrier-versus-non-carrier maps and do not establish allele-specific hotspot targeting.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).

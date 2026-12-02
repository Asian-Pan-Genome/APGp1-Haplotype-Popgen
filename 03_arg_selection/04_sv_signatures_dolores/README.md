# Long-persisting clades and structural variation

Connect long-persisting SNP-ARG clades with SCRs and inversions (Supplementary Fig. 59).

## Inputs and study settings

Use the 97-unrelated-person CHA LR/SR comparison, Relate ARGs and the corresponding maps and structural annotations.

## Analysis

The canonical implementation is in `05_complex_regions/03_dolores`; this directory provides a navigation entry rather than a second implementation. Retain clades with ≥10 supporting mutations, span ≥50 kb and 10 to N−10 carrier haplotypes. Significance requires both DoLoReS tests to exceed −log10(P) = 12.

## Outputs

Filtered clades, merged significant intervals and SCR/inversion intersections.

## Available files

| Entry | Role |
| --- | --- |
| [../../05_complex_regions/03_dolores/README.md](../../05_complex_regions/03_dolores/README.md) | Canonical DoLoReS workflow |

## Availability

The entries above contain the available implementation. Set local paths and supply the study inputs before running; large genomic inputs are external resources.

## Interpretation

Persistence is evaluated from SNP genealogies and can be associated with structural features. It is not a calibrated positive-selection test of each overlapping SV.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).

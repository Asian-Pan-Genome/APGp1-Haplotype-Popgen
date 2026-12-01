# Recombination-map comparison and hotspots

Compare assembly, short-read and published CHM13-native 1kGP maps across genomic resolutions (Fig. 2a,d; Supplementary Figs. 11–12).

## Inputs and study settings

Use matched coordinate systems, map units, accessibility masks and population labels. Obtain the published CHM13-native maps from the resource linked in the repository main README.

## Analysis

Sample 1,000 coordinates per autosome for Spearman comparisons and exclude inaccessible positions and values exceeding 1,000 times the corresponding mean rate in either map. Define hotspots at >10 times the chromosome mean. For overlap comparisons, use non-overlapping 1-kb bins and label a bin as a hotspot when any span exceeds the rate threshold. Test motif overlap with 1,000 block-wise shuffles in 100-kb blocks to preserve local motif density.

## Outputs

Correlation summaries by scale and map pair, hotspot intervals/overlap tables and motif-enrichment null distributions.

## Available files

| Entry | Role |
| --- | --- |
| [../01_correlation.ipynb](../01_correlation.ipynb) | Existing map-comparison notebook |
| [../02_hotspot_overlap.ipynb](../02_hotspot_overlap.ipynb) | Hotspot overlap |
| [../03_prdm_hotspot_enrichment.ipynb](../03_prdm_hotspot_enrichment.ipynb) | Motif enrichment |

## Availability

The linked notebooks contain the existing analyses. No separate finalized wrapper or frozen map/mask manifest is supplied in this subdirectory.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../../README.md#data-access).

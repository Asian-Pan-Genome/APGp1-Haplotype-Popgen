# SNP ARG construction and matched comparisons

Infer SNP genealogies from assembly-derived and short-read callsets and compare their internal consistency (Fig. 3a; Supplementary Figs. 16–19).

## Inputs and study settings

Use CHM13v2.0 SNPs, the specified CHA sample lists, the eight-way great-ape ancestral alignment and population-averaged masked Pyrho maps. The genome-wide analysis is described for 99 unrelated CHA individuals; filenames containing `.97` identify a filtered run and must retain their actual sample list. The 97-person DoLoReS analysis is documented separately.

## Analysis

Exclude non-SNP variants. tsinfer may retain multiallelic SNPs, unknown ancestral states and some missing genotypes; SINGER/Relate use non-missing, segregating biallelic SNPs with known ancestral states. The assembly processing excludes individuals with ≥5% missingness on any autosome, then sites with >10% missingness. Use mutation rate 1.25 × 10⁻⁸ and Ne = 20,000 for HLA SINGER/Relate. Compare both full callsets and matched-site datasets, keeping sample order, allele identity and coordinate masks consistent. Extra mutation nodes per variant measure deviation from a single-mutation mapping within the inferred genealogy.

## Outputs

Dated tree sequences, inference logs, exact sample/site membership and mutation-mapping summaries for matched datasets.

## Available files

| Entry | Role |
| --- | --- |
| [LR_processing.md](LR_processing.md) | Existing assembly-data processing notes; the historical heading calls these short-read steps |
| [SR_processing.md](SR_processing.md) | Existing SR processing notes |
| [intersect_sites.md](intersect_sites.md) | Shared-site IGD construction |
| [igd_intersect_sites.py](igd_intersect_sites.py) | Intersect IGD sites |
| [make_args.py](make_args.py) | ARG construction driver |
| [igd_run_tsinfer.py](igd_run_tsinfer.py) | tsinfer wrapper |
| [ts_stats.py](ts_stats.py) | ARG statistics |
| [singer.sh](singer.sh) | Existing HLA SINGER launch example |
| [relate.sh](relate.sh) | Relate launch example |
| [config/README.md](config/README.md) | Configuration and study-specific settings |

## Availability

Existing inference scripts and processing notes are included. They retain run-specific path and sampling settings. The final matched-run manifest, complete input audit and all benchmark plot-generation inputs are not bundled.

## Interpretation

These ARGs model SNP genealogies on a colinear reference. Lower mutation-mapping conflict is an internal-consistency result, not direct proof that every local genealogy is correct.

Source: revised manuscript, response and supplementary information (28 November 2026); [study resources and access](../../README.md#data-access).

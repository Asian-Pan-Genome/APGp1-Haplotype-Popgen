# SNP ARG construction and matched comparisons

Infer SNP genealogies from assembly-derived and short-read callsets and compare their internal consistency.

## Inputs

Use CHM13v2.0 SNPs, the specified CHA sample lists, the eight-way great-ape ancestral alignment and population-averaged masked Pyrho maps. The genome-wide analysis is described for 97 unrelated CHA individuals.

## Analysis steps

1) Exclude non-SNP variants. tsinfer may retain multiallelic SNPs, unknown ancestral states and some missing genotypes; SINGER/Relate use non-missing, segregating biallelic SNPs with known ancestral states.
2) The assembly processing excludes individuals with ≥5% missingness on any autosome, then sites with >10% missingness.
3) Use mutation rate 1.25 × 10⁻⁸ and Ne = 20,000 for HLA SINGER/Relate.
4) Compare both full callsets and matched-site datasets, keeping sample order, allele identity and coordinate masks consistent.

## Outputs

Dated tree sequences, inference logs, exact sample/site membership and mutation-mapping summaries for matched datasets.

## Available files

| Entry | Role |
| --- | --- |
| [LR_processing.md](LR_processing.md) | assembly-data processing notes; the historical heading calls these short-read steps |
| [SR_processing.md](SR_processing.md) | SR processing notes |
| [intersect_sites.md](intersect_sites.md) | Shared-site IGD construction |
| [igd_intersect_sites.py](igd_intersect_sites.py) | Intersect IGD sites |
| [make_args.py](make_args.py) | ARG construction driver |
| [igd_run_tsinfer.py](igd_run_tsinfer.py) | tsinfer wrapper |
| [ts_stats.py](ts_stats.py) | ARG statistics |
| [singer.sh](singer.sh) | Existing HLA SINGER launch example |
| [relate.sh](relate.sh) | Relate launch example |
| [config/README.md](config/README.md) | Configuration and study-specific settings |


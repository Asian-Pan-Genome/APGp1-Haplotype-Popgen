# Flanking linkage disequilibrium analysis

The scripts compare LD between the regions flanking a target SCR
with LD in matched genomic backgrounds.
## Contents

- [Workflow](#workflow)
- [Requirements](#requirements)
- [Block D′](#background-block-ld)
- [Median flanking r²](#median-flanking-r2)

## Workflow

| Script | Main outputs |
| --- | --- |
| [`background_block_ld.py`](background_block_ld.py) | Block D′, maximum cross-flank D′, and the fraction of significant block pairs |
| [`median_flanking_r2.py`](median_flanking_r2.py) | Median and maximum r² across individual cross-flank SNP pairs |

## Requirements

- Python 3.9 or later
- [bcftools](https://github.com/samtools/bcftools)

<a id="background-block-ld"></a>

## Block D′

`background_block_ld.py` divides each flank into windows, applies SNP and window
QC, and calculates multiallelic D′ for all eligible left × right window pairs.
When a window exceeds the SNP cap, a subset is selected using haplotype entropy.
Distance-matched background pairs provide empirical P values for individual
pairs, while matched background regions provide an empirical P value for the
maximum D′.

<a id="block-ld-quick-start"></a>

### Run

This example uses **20 non-overlapping 2.5-kb windows per side** (50 kb per flank)
and retains 3–7 SNPs per eligible window. It requests 1,000 background pairs per
reference-distance pool and 1,000 background regions per target:

```bash
python3 background_block_ld.py \
  ${region}.bed simple.bed pan_phased.maf5.vcf.gz \
  --output-prefix ${region}_ld \
  --window-bp 2500 \
  --block-count 20 \
  --max-flank-bp 50000 \
  --background-pairs-per-distance 1000 \
  --min-snps-per-block 3 \
  --max-snps-per-block 7 \
  --background-regions 1000 \
  --pair-significance-threshold 0.01 \
  --seed 23 --threads 2 \
  --skip-region-entropy-matching \
  --skip-background-region-pair-p \
  --max-attempt-factor 50 \
  --region-match-fallback nearest \
  --region-fallback-max-score 5 \
  --region-batch-size 5000 \
  --pair-batch-size 20000 \
  --min-maf 0.05 \
  --skip-pair-test \
  --background-region-attempts 20000
```

<a id="block-ld-parameters"></a>

### Common parameters

The table lists **script defaults**; the example overrides several of them.

| Parameter | Default | Description |
| --- | --- | --- |
| `--window-bp` / `--window-step-bp` | 10000 / window width | Window width and step; a smaller step creates sliding windows |
| `--block-count` / `--max-flank-bp` | 10 / 100000 | Windows **per side** and maximum per-side span |
| `--min-snps-per-block` / `--max-snps-per-block` | 10 / 10 | Minimum eligible SNP count and maximum number retained per window |
| `--min-maf` | 0.1 | Minimum SNP MAF; set 0.05 explicitly for a 5% cutoff |
| `--max-site-missing-rate` | 0.05 | Maximum genotype missingness per SNP |
| `--max-window-missing-filtered-fraction` | 0.10 | Maximum fraction of sites removed from a window by the missingness filter |
| `--min-pair-complete-haplotype-fraction` | 0.20 | Minimum fraction of complete haplotype chromosomes shared across a block pair, relative to twice the sample count; at least two are also required |
| `--background-pairs-per-distance` | 5000 | Accepted background pairs per reference distance; target pairs at the same distance share a pool |
| `--pair-distance-tolerance` | 0.10 | Relative tolerance for background window-center distances (±10%); SNP counts are not exactly matched by default |
| `--background-regions` | 1000 | Accepted background regions per target |
| `--background-region-attempts` | Unset | Maximum region candidates evaluated per target; when unset, uses `--background-regions × --max-attempt-factor` |
| `--max-attempt-factor` | 20 | Candidate-budget multiplier for pair pools and for regions without an absolute budget |
| `--region-length-tolerance-bp` | 10000 | Maximum absolute central-length difference, in bp |
| `--region-block-count-tolerance` | 1 | Per-side available-block count tolerance; left/right swapping is allowed |
| `--region-entropy-max-wasserstein` | 0.05 | Entropy-distribution matching threshold, in nats, when enabled |
| `--region-match-fallback` / `--region-fallback-max-score` | nearest / 2 | Fallback strategy and maximum matching score; `none` requires strict matches |
| `--pair-significance-threshold` | 0.01 | Count pairs with empirical P strictly below this threshold |
| `--threads` | 4 | Background worker threads |

### Outputs

For `--output-prefix ${region}_ld`:

| Suffix | Contents |
| --- | --- |
| `.summary.tsv` | One row per target: maximum D′, region-level P value, overall significant-pair fraction, counts, and status |
| `.target_pairs.tsv` | All cross-flank window pairs, with D′, pair P values, retained SNP counts, missing-filtered SNP counts, coordinates, and QC status |
| `.background_pairs.tsv` | Accepted background pairs used in reference pools |
| `.background_regions.tsv` / `.background_regions.bed` | Selected background-region statistics and central coordinates; the BED excludes flanks |
| `.run.json` / `.log` | Successful-run settings and diagnostics / live progress log |

Use `max_dprime` and `region_max_empirical_p` for the regional maximum test,
`pair_nominal_p` for individual pair tests, and `significant_pair_fraction` for
the overall fraction of significant pairs.

To calculate the **maximum significant-pair fraction** while extending the two
flanks independently, run this postprocessing step:

```bash
python3 summarize_flanking_pair_significance.py \
  block_ld.target_pairs.tsv \
  --output-prefix block_ld.fractions \
  --p-threshold 0.01 --expansion-mode independent
```

This writes `.summary.tsv` and `.expansion.tsv`, reporting
`overall_significant_pair_fraction` and `max_prefix_significant_pair_fraction`
over `L1–Li × R1–Rj`, where `L1` and `R1` are the windows nearest the core.

<a id="median-flanking-r2"></a>

## Median flanking r²

`median_flanking_r2.py` calculates r² for all valid left-flank × right-flank SNP
pairs and reports their median and maximum. Backgrounds are matched for central
length and per-side SNP counts, allowing a left/right swap. Strict matches are
used first, with the closest remaining matches used as fallback if needed.

<a id="median-r2-quick-start"></a>

### Run

The target BED must contain exactly one interval. This example requests 100-kb
flanks and 1,000 valid background regions from 20,000 candidate-generation attempts:

```bash
mkdir -p results

python3 median_flanking_r2.py \
  ${region}.bed simple.bed pan_phased.maf5.vcf.gz \
  --output-prefix results/${region}_flanking_r2 \
  --flank-bp 100000 \
  --min-maf 0.05 \
  --max-site-missing-rate 0.05
```

<a id="median-r2-parameters"></a>

### Common parameters

| Parameter | Default | Description |
| --- | --- | --- |
| `--flank-bp` | Required | Requested width per side, in bp |
| `--min-maf` / `--max-site-missing-rate` | 0.05 / 0.05 | Minimum SNP MAF and maximum genotype missingness |
| `--min-pair-haplotypes` | 4 | Minimum jointly called haplotypes per SNP pair |
| `--length-tolerance-bp` | 10000 | Absolute background central-length tolerance |
| `--snp-count-tolerance` | 0.10 | Relative SNP-count tolerance per aligned side, rounded up to an integer count |
| `--attempts` | 20000 | Number of candidate-generation attempts |
| `--backgrounds` | 1000 | Requested number of valid backgrounds |
| `--allow-background-flank-extension` | Off | Allow background flanks beyond BED boundaries and waive their completeness requirement for P values |
| `--batch-size` | 500 | Candidate batch size; not a thread count |
| `--seed` | 1 | Sampling seed |

### Outputs

| Suffix | Contents |
| --- | --- |
| `.summary.tsv` | Target `median_r2` / `max_r2`, their upper-tail empirical P values, background counts, and status |
| `.backgrounds.tsv` | Each evaluated background's coordinates, r² summaries, SNP counts, and match diagnostics |
| `.log` | Stderr log created by the example command's redirection |

Empirical P values may be `NA` if the target flanks are shorter than requested,
too few valid backgrounds are available, or background flanks fail the applicable
completeness requirement. Check `status` and `valid_backgrounds` for details.

## Revised primary analysis and outputs

The main analysis uses median cross-flank SNP r² in the two 100-kb flanks, with SNP MAF ≥0.05 and missingness ≤0.05. Compare against 1,000 simple-region controls selected from up to 20,000 attempts, matching core length within 10 kb and prioritizing flanking SNP counts within 10%, allowing a left/right swap. Apply the same statistic/filtering to local controls within ±5 Mb for nominal outliers. Report a P value only with complete target flanks and the requested valid-control count. The study identifies 139 nominal outliers, 103 retaining local-background support (Fig. 5a; Supplementary Fig. 39; Supplementary Table 21).

The multiallelic D′ analysis is complementary: 20 × 2.5-kb blocks per 50-kb flank, pair-specific complete haplotypes and up to seven informative SNPs per block. Region maxima must be compared with background maxima; pair tests use distance-matched background pairs. Keep region-level P values, significant-pair fractions and boundary-prefix maxima as separate outputs. The detailed run recipes above describe the included implementation.

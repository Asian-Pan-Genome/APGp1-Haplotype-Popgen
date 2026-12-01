# Repeat-mask sensitivity of haplotype blocks

This analysis tests how much the assembly-versus-short-read block comparison depends on repeat-associated markers. The same unrelated individuals, PLINK parameters and genomic masks are used for each paired comparison.

Compare the original inputs with tandem-repeat/homopolymer-filtered inputs and STR-filtered inputs, including the type-specific exclusions used for the full assembly callset. Blocks are then compared across length thresholds after merging overlapping intervals and excluding masked bases from coverage.

**Inputs:** Prepared autosomal VCFs, sample keep-lists and GIAB v3.6 repeat masks. Copy `config.example.sh` to `config.local.sh` and supply the actual mask paths and upstream filtering entries.

The `APGp1`, `APGp1_R1_response` and `APGp1_str` workflows retain the original, TR/homopolymer and STR comparisons. Outputs include PLINK blocks, BED intervals, descriptive length summaries and common-marker counts. Run the configured `prepare` and `blocks` stages before the block summaries. The final mask-aware union-coverage entry remains to be supplied in the configuration; descriptive span sums are not that calculation.

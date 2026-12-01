# Repeat-mask sensitivity of haplotype blocks

This module compares marker-defined haplotype blocks before and after repeat-associated variants are excluded. It retains the assembly callset comparisons used to assess whether block structure depends on tandem-repeat, homopolymer or STR-associated markers.

## Workflow

Prepared chromosome VCFs first pass through the original sample selection and PLINK quality filters. The original, TR/homopolymer-filtered and STR-filtered analyses use separate work directories, so their inputs and results remain distinguishable.

PLINK then infers population-wide blocks from common markers (MAF ≥0.05). Comparing SNP-only, SNP–indel and full callsets, including the type-specific STR exclusions, shows how the available marker set changes block boundaries and descriptive span summaries. The local HaploBlocker analysis is a separate workflow.

Chromosome results can be combined into BED intervals and summarized using the supplied length ranges. These descriptive sums are distinct from the final mask-aware union-coverage calculation, whose entry is left blank in the configuration. A centromere-bridging block links informative flanking markers; it does not establish linkage inside the masked sequence.

## Inputs and dependencies

Use prepared autosomal VCFs on T2T-CHM13v2.0 coordinates and the matching unrelated-sample keep-list. VCF/PLINK endpoints are 1-based; exported BED intervals are 0-based and half-open. The revision response cites GIAB v3.6; actual repeat-mask paths and upstream filtering entries are left for the author to fill in `config.example.sh`. The recorded easy-region resource is `chm13.pm151a-v2.easy.bed`.

The study used PLINK v1.90b7.2. Bash and standard command-line text tools are required; the optional easy-region span summary also uses bedtools. Full parameters and input filename patterns stay in the configuration and scripts.

## Run

```bash
cp config.example.sh config.local.sh
# Set the input and output paths in config.local.sh.
bash APGp1/cmd prepare
bash APGp1/cmd blocks
bash APGp1/block/cmd merge
bash APGp1/block/cmd lengths
```

Use `APGp1_R1_response` for the TR/homopolymer-filtered inputs and `APGp1_str` for the STR comparisons. The separate `marker-counts` phase produces the common-marker count table. Main outputs are PLINK block files, combined BED intervals, descriptive length summaries and marker counts under the configured work directory.

# HiFi support for pangenome-private SNPs

This module measures how conventional HiFi read alignment and variant calling reproduce pangenome-private SNP alleles and genotypes in 160 APGp1 individuals. The HiFi reads also contributed to the assemblies, so the comparison measures agreement with another analysis of the same sequencing data.

## Workflow

1. **Define matched targets.** Start from normalized, autosomal pangenome-private and shared SNP callsets. Recalculate allele counts and frequencies in the 160 matched individuals, select one reproducible ALT carrier per site for the site comparison, and retain every private-SNP ALT carrier for genotype comparisons.
2. **Evaluate HiFi evidence.** Compare exact chromosome, position, REF and ALT against DeepVariant calls, ignoring phase when comparing allele dosage. Examine unresolved targets with read pileups. Insufficient coverage is excluded from the evaluable denominator.
3. **Summarize support.** Produce site and carrier summaries, including per-sample tables stratified by minor allele frequency and GIAB sequence context. DeepVariant re-call and combined HiFi support use evaluable targets as their denominator; exact-genotype concordance is conditional on a high-confidence DeepVariant genotype. GIAB categories overlap, and singletons are included in MAF <1%.

## Inputs and dependencies

- Normalized SNP BCFs (`chr1`–`chr22`): `0001.bcf` for pangenome-private alleles and `0003.bcf` for shared alleles.
- Single-sample DeepVariant VCFs and indexed primary-alignment BAMs from prepared HiFi reads. The revised supplementary method specifies 33× inputs; the supplied wrappers do not perform downsampling. The existing sample-to-HiFi mapping appends `-01`.
- The exact T2T-CHM13v2.0 FASTA used for alignment/calling, and six GIAB v3.6 BED masks: easy, difficult, homopolymer, tandem repeat, low mappability and segmental duplication. VCF positions are 1-based; BED intervals are 0-based, half-open. Resource links and expected mask checksums are recorded in `resources.tsv`; the original FASTA identity and local input manifests remain to be supplied.
- Bash, Python 3 (standard library), BCFtools, SAMtools (study version 1.19.2), and Slurm for the supplied submission command. The optional read-generation examples additionally use minimap2, DeepVariant 1.6.0, Singularity, bgzip and tabix.

## Run

Set resource paths in `00.config.sh`, or provide a private shell file containing path assignments through `HIFI_CONFIG`. Use a fresh output directory and make executables available through `PATH`.

```bash
HIFI_CONFIG=/path/to/private_paths.sh bash cmd
```

The command submits target preparation, validation and summaries with dependencies. It expects existing HiFi calls for all autosomes; the included alignment/DeepVariant examples cover one sample and chr1–chr4 and do not perform downsampling.

## Outputs

`WORK/results` contains per-sample, per-chromosome evidence classifications. `WORK/summary` contains the primary-carrier site table, all-carrier private-SNP table, per-sample table and per-sample context/frequency tables. This module produces tables; Ts/Tv calculations and plotting are outside the supplied code.

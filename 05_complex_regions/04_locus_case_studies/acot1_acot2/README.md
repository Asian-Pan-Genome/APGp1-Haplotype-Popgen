# ACOT1/ACOT2 locus

This workflow examines balancing selection at the ACOT1/ACOT2 copy-number polymorphism using assembly-derived variants and supporting long-read alignments. All genomic coordinates refer to T2T-CHM13v2.0.

## 1. Comparative Analysis of ACOT structural haplotype

Comparative analysis of ACOT-containing sequence bundles across humans, gorillas, chimpanzees, bonobos, orangutans, and macaques haplotype-resolved assemblies. Analyses include the characterization of intraspecific copy-number variation and comparative mapping of deletion breakpoints to investigate the evolutionary origins and recurrence of deletion events across primate lineages.
1. `Struc_Hap/bundle.fa` and `Struc_Hap/mfa.seg.fa`: Decomposed sequence bundles of human and macaque, respectively.
2. `Struc_Hap/break_point_view.sh`: Script for generating sequence alignments to visualize deletion breakpoints, using `Struc_Hap/pon_ref.fa` as the reference sequence.

## 2. Balancing selection

Scripts in `balancing_selection/`:

1. Extract derived allele counts from polarized, PanMask-filtered SNPs in the unrelated APGp1-CHA cohort (`01.get_derived.info.sh`).
2. Scan each autosome using standardized unfolded BetaScan β(1) scores with a 5-kb window, frequency matching parameter p = 2, minimum allele frequency 0.05 and θ = 0.0008 (`02.betascan.sh`).
3. Combine scores across all 22 autosomes and identify the genome-wide top 1% and 5% of SNPs (`03.merge.sh`).
4. Extract candidate SNPs and the ACOT deletion record to examine their haplotype association in the assembly-derived variant set and inspect the corresponding HPRC2 variants (`04.extract_acot_variants.sh`).

**Inputs:** Polarized CHA SNP/SV VCFs, the assembly-derived chromosome 14 SNP/SV VCF and the HPRC2 VCF. The included `acot.bed` contains the original top-1% SNPs at the locus.

**Outputs:** Genome-wide BetaScan scores, percentile-based candidate lists, and locus-specific VCFs and genotypes for LD inspection.

Run `run.sh` from `balancing_selection/` to generate the genome-wide scores and candidate lists, then run `04.extract_acot_variants.sh` for the locus-specific analysis. Set `VCF_ROOT` and `BETASCAN` for the scan, and `VCF` for locus extraction.

## 3. Long-read validation

`read_validation/01.extract_reads.sh` extracts and indexes HiFi and available parental ONT alignments at chr14:67,735,000–67,793,500 for the samples listed in `samples.tsv`. These regional BAM files support read-level inspection of the ACOT structural haplotypes and deletion breakpoints.

**Input:** Indexed CHM13-aligned BAM files (set `BAM_ROOT`). **Output:** Regional BAM files and their indexes for visualization in IGV.

## Dependencies

BetaScan, Python, BCFtools and SAMtools.

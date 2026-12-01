# Short-read small-variant calling

This workflow produces the short-read SNP and small-indel callsets used for matched comparisons with assembly-derived variants in 160 APGp1 individuals. Reference-specific configurations support T2T-CHM13v2.0 and GRCh38.

Quality-filtered reads are aligned with BWA-MEM and processed into analysis-ready BAMs. GATK then generates per-sample GVCFs, jointly genotypes the cohort and recalibrates SNPs and indels separately. Autosomal and PAR variants are filtered for missingness <5%, MAC ≥1 and HWE P >1e-10; non-PAR sex-chromosome variants use the appropriate haploid representation without HWE filtering.

**Inputs:** Paired-end reads, sample lists, a reference FASTA and compatible known-site/truth VCFs. Set paths in `config/chm13.config` or `config/hg38.config` and use the numbered scripts in `scripts/`.

**Outputs:** Processed BAMs, GVCFs and recalibrated cohort VCFs. Exact allele matching against assembly calls is described in [validation](../03_validation/README.md).

The supplied scripts implement small-variant calling. The study additionally uses Manta for per-sample SV discovery comparisons and PanGenie for genotyping assembly-discovered SVs; these are separate analyses.

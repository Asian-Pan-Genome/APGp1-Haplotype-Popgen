# Short-read processing scripts

The numbered stages prepare the reference, align reads and process BAMs, then generate GVCFs, jointly genotype samples and recalibrate SNPs and indels. Their order follows the dependency of each data product on the preceding stage.

Supply a reference-specific configuration, read/sample inputs and the required GATK resources. Outputs progress from reference indexes and BAMs to per-sample GVCFs and filtered cohort VCFs. Script arguments and local path settings remain in the supplied files; the overall analysis is described in the [short-read workflow](../README.md).

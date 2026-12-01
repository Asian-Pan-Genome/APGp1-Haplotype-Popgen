# HiFi support for pangenome-private SNPs

This workflow measures HiFi alignment-based support for pangenome-private SNP alleles and genotypes in 160 APGp1 individuals. The reads also contributed to the assemblies; results measure agreement between analyses of the same data.

Exact allele matching defines private and shared targets. One reproducible ALT carrier per site supports the site-level comparison; all private-SNP ALT carriers contribute to genotype summaries. DeepVariant calls are evaluated first, with targeted read pileups providing additional evidence for unresolved targets. Insufficient coverage is excluded from evaluable denominators.

Report DeepVariant re-call, combined HiFi support and conditional exact-genotype concordance separately. The last metric is conditional on a high-confidence DeepVariant genotype; context categories overlap and singletons are included in MAF <1%.

**Inputs:** Private `0001.bcf` and shared `0003.bcf` SNP sets, prepared DeepVariant VCFs, indexed HiFi BAMs, the exact CHM13 FASTA and GIAB masks. Set paths in `00.config.sh` or a shell file supplied through `HIFI_CONFIG`; resource versions are listed in `resources.tsv`.

Run `HIFI_CONFIG=/path/to/private_paths.sh bash cmd` with Slurm, Python, BCFtools and SAMtools available. Outputs under `WORK/results` and `WORK/summary` contain site, carrier and per-sample/context tables. Examples cover part of one sample; supply complete prepared inputs. Ts/Tv and plotting are separate.

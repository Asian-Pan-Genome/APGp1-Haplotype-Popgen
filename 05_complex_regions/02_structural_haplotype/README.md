# Structural haplotypes and flanking linkage

The revised study applies a common automated refinement across 2,111 autosomal SCRs. Extract each SCR with ±5-kb flanks from the 536 sampled haplotypes and exclude gapped sequences. Initial TRF v4.10.0 masking uses identity ≥80% and repeat length >600 bp. PGR-TK v0.6.0 tests the three (k,w,min-span) combinations (56,48,12), (31,20,12), (17,10,8), crossed with branch sizes 32/16/8 and a 1,000-bp bundle cutoff; select the parameter set with maximum mean principal-bundle coverage. The -r setting follows sequence length.

| Workflow | Contents |
| --- | --- |
| [Struc_Hap/README.md](Struc_Hap/README.md) | Ranked consensus refinement, remapping, internal-indel splitting and protected short-bundle filtering |
| [Flank_LD/README.md](Flank_LD/README.md) | Median SNP r², multiallelic D′ and matched/local controls |
| [Statistics_and_Visualization/README.md](Statistics_and_Visualization/README.md) | EAS–AFR Fst, frequencies and comparison with manual labels |

# Haplotype-statistic neutral simulations

Each replicate and chromosome shares one neutral genealogy across the XP and within-population marker families. Marker templates preserve the observed ordering, density and frequency context before selscan scoring and autosome-wide normalization.

The assembly analysis shares the frozen PBS model; PanGenie CHB/CEU/YRI uses its independent model. Ten replicates are configured. Preserve the complete observed XP templates, including low-focal-MAF markers where present, while using the within-population template appropriate to selscan 2.0.0. nSL is retained for diagnostics and excluded from the final candidate set.

**Inputs:** Phased marker templates, observed scores, reference lengths and recombination maps. Set paths, binaries, environments and cluster resources in `config.sh`; run preflight before `submit_all.sh`.

**Outputs:** Simulated variants, normalized all-marker/SV scores and merged neutral tables. Python requires numpy, pandas, demes, msprime and stdpopsim; scoring uses selscan/norm and BCFtools. R/qvalue supports historical diagnostics. Native SNP-only window summaries precede the later all-marker, leave-focal-out pairing required for final calibration; that builder is not included here.

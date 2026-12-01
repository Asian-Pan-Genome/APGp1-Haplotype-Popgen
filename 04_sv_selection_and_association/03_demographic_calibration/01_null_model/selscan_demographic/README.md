# Haplotype-statistic demographic simulations

This workflow generates neutral scores for XP-EHH, XP-nSL, nSL and iHH12. The assembly analysis shares the frozen demographic model used by PBS; the PanGenie CHB/CEU/YRI analysis remains independent.

Observed phased variants define the marker templates. Each replicate and chromosome shares one simulated genealogy across the XP and within-population marker families. The resulting scores are normalized and merged for downstream calibration. Ten replicates are configured. nSL is retained for diagnostics and is excluded from the paper's final four-statistic candidate set.

Configure input patterns, observed scores, software paths, environments and the Slurm partition in `config.sh`. Dependencies include Python with numpy, pandas, demes, msprime and stdpopsim; bcftools; selscan 2.0.0 and the matching norm binary; and R/qvalue for historical diagnostics. Run preflight before `submit_all.sh`.

Outputs under `WORK` include templates, simulated variants, normalized all-marker/SV scores and neutral score tables. The original window summaries use SNPs only. The later all-marker, leave-focal-out site/region pairing step must be supplied separately for the revised calibration.

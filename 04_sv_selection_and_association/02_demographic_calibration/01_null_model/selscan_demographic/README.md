# Haplotype-statistic neutral simulations

Generate neutral XP-EHH, XP-nSL, nSL and iHH12 scores while retaining the observed marker context.

Assembly and PanGenie analyses use separate population-history models.

## Inputs

Phased marker templates, observed scores, reference lengths and recombination maps. Set paths, binaries, environments and cluster resources in [config.sh](config.sh). Assembly simulations use the shared [fitted model](../models/assembly/README.md); PanGenie CHB/CEU/YRI uses OutOfAfrica_3G09.

## Workflow

1. Prepare XP and within-population marker templates and normalize observed scores. Preserve the complete XP template, including low-focal-MAF markers where present.
2. Simulate ten autosomal replicates. Within each replicate/chromosome, the XP and within-population marker families share one neutral genealogy.
3. Run selscan and normalize scores across autosomes within each replicate.
4. Merge neutral tables and calculate matched empirical probabilities with [07.empirical_p.sh](07.empirical_p.sh). This step writes site/window P values, combines the SV results and runs the joint-null calibration. Downstream calibration uses paired site/regional scores, with the focal SV excluded from its haplotype window.

Run [00.preflight.sh](00.preflight.sh) before the Slurm entry [submit_all.sh](submit_all.sh). Dependencies are Python with NumPy, pandas, demes, msprime and stdpopsim, plus BCFtools and selscan/norm.

## Outputs

Simulated markers, normalized marker/SV scores and merged neutral tables under `WORK`. For each statistic, `${stat}.empirical.p.tsv` contains site and paired window probabilities, and `${stat}.windows.empirical.p.tsv` contains window-level results. Combined tables include all SVs and the common four-statistic subset used for joint-null calibration. nSL supports comparisons with the earlier five-statistic scan; the final candidate definition uses PBS, XP-EHH, XP-nSL and iHH12.

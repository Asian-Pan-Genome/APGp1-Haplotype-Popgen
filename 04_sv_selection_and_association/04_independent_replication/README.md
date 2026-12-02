# Independent PanGenie-based replication

Test whether discovery signals recur in independently genotyped 1kGP populations.

## Inputs and Analysis

Starting from the final 378 discovery SV candidates, we performed separate selection scan replications in PanGenie-genotyped 103 CHB, 99 CEU and 108 YRI individuals using the [APGp1+HPRCy1+HGSVC3 panel](https://genome.zju.edu.cn/APG/graph/). Recalculate sample-specific allele counts and statistical testability.

Recompute selection scans, neutral simulations, matched controls and empirical site/region P values in the replication dataset.

PBS order is CHB, CEU, YRI; XP scores support CHB relative to YRI. 

We use the corresponding [OutOfAfrica_3G09 neutral model](./OutOfAfrica_3G09.yaml) from stdpopsim (Adrion et al. 2020).

Replication requires concordant focal-population evidence meeting the same site/region criteria, rather than copying discovery scores.

## Outputs

Replicated candidates.

## Available files

| Script | Contents |
| --- | --- |
| [../02_demographic_calibration/01_null_model/README.md](../02_demographic_calibration/01_null_model/README.md) | see PBS/haplotype neutral-simulation modules |

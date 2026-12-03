# Independent PanGenie-based replication

Test whether discovery signals recur in independently genotyped 1kGP populations.

## Inputs and Analysis

Starting from the final 378 discovery SV candidates, we performed separate selection scan replications in PanGenie-genotyped 103 CHB, 99 CEU and 108 YRI individuals using the [APGp1+HPRCy1+HGSVC3 panel](https://genome.zju.edu.cn/APG/graph/). Recalculate sample-specific allele counts and statistical testability.

Recompute selection scans, neutral simulations, matched controls and empirical site/region P values in the replication dataset.

PBS order is CHB, CEU, YRI; XP scores support CHB relative to YRI. 

We use the corresponding [OutOfAfrica_3G09 neutral model](./OutOfAfrica_3G09.yaml) from stdpopsim (Adrion et al. 2020).

Replication requires concordant focal-population evidence meeting the same site/region criteria, rather than copying discovery scores.

Phased small variant callset:[CHM13 based 1kGP 3202 reference panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/)

Aligned reads against hg38 for 103 CHB, 99 CEU and 108 YRI unrelated individuals:[1kGP CRAMs](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index)
 
## Outputs

Replicated candidates.

## Available files

| Script | Contents |
| --- | --- |
| [../02_demographic_calibration/01_null_model/README.md](../02_demographic_calibration/01_null_model/README.md) | see PBS/haplotype neutral-simulation modules |

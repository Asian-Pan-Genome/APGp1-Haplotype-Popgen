# Independent replication in PanGenie-genotyped 1KGP data

Repeat the selection scan and calibration in 103 CHB, 99 CEU and 108 YRI individuals genotyped with the APGp1+ panel. Use CHB as the focal population and the independent OutOfAfrica_3G09 demographic model.

Recalculate statistics, neutral controls and site/regional P values within this dataset. Replication requires concordant support under the same joint criteria used for discovery. In the paper, 248 of the 378 candidates meet complete-genotype requirements and 132 replicate.

Inputs are the PanGenie VCFs, final candidate IDs, sample lists and model/maps. Outputs are testability and replicated-support tables. Simulation components are provided in the calibration modules; dedicated replication-assembly scripts are not yet included here. The separate matched-APGp1 genotypability analysis addresses variant recovery rather than replication.

# Neutral demographic models and simulations

Neutral simulations provide a reference for distinguishing unusually strong selection statistics from patterns expected under population history.

For the assembly panel, PBS and haplotype-based simulations use the same frozen CHA/OTH/AFR model in `models/assembly/`. The PBS module also retains the folded-SFS fitting workflow. Haplotype simulations preserve the observed marker templates and generate ten neutral replicates. PanGenie CHB/CEU/YRI simulations form an independent supporting analysis.

Inputs include the supplied model and sample lists, phased variant data, observed scores, the CHM13 recombination map and callable-region information. Outputs are neutral variants, scores and matching metadata for downstream calibration. Edit each module's `config.sh` for local data, software and cluster settings before running.

The calibration and final candidate-assembly steps are tracked separately in `02_calibration_and_fdr/`.

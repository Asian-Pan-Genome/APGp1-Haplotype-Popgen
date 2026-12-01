# SV selection and functional associations

These workflows prioritize linked SV candidates on positively selected haplotypes in APGp1-CHA. The final study set contains 378 autosomal SVs supported by PBS, XP-EHH, XP-nSL or iHH12 after demographic calibration, with an estimated union FDR of 0.39.

1. [Polarize alleles](00_sv_allele_polorization/README.md) using ancestral sequences and ape outgroups, then prepare phased selection inputs.
2. [Calculate selection scores](01_selection_scan/README.md) and [calibrate site/regional evidence](03_demographic_calibration/README.md) against neutral demographic simulations. nSL is retained for diagnostics and excluded from the final set.
3. [Assess independent replication](04_independent_replication/README.md) in PanGenie-genotyped CHB/CEU/YRI data, separately from [genotypability](05_candidate_genotypability/README.md) in matched APGp1 short reads.
4. [Annotate functional context](02_functional_relevance/README.md) through public SV resources, LD, eQTLs, genes and UK Biobank associations.

Use the final SV identifiers consistently across downstream analyses. Selection support, database representation, genotypability and functional association are separate evidence layers. The calibration README identifies the code still needed for a complete rerun of the final candidate/FDR workflow.

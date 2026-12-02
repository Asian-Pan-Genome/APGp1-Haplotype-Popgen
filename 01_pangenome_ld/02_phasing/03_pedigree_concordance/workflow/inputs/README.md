# Sample and pedigree inputs

[136.probands.list](136.probands.list) contains the evaluation probands; [160.sample.child-01.list](160.sample.child-01.list) contains the full statistical target cohort. Each file has one original sample ID per line.

Supply `136_trio-01.sample.fam` locally with three tab-separated columns: child, father, mother. A format example is in [pedigree.example.tsv](pedigree.example.tsv). The upstream trio-member list can be derived by collecting the three columns and removing duplicate IDs. Sample IDs must match the VCF/BCF headers.

# UK Biobank SV associations

This workflow tests whether matched candidate SVs are associated with protein abundance, metabolites or disease phenotypes in UK Biobank. The revised analysis starts from the final 378 candidates; the study's association cohort contains 328,896 QC-passed European-ancestry participants.

First prepare GRCh38 candidate matches against individual DRAGEN callsets using CrossMap and Truvari, retaining the relationship between candidate IDs and the resulting SV records. This matching is upstream of the supplied association runner.

`run_pipeline.sh` then filters the prepared SV callset, extracts additive genotype dosages and combines them with the supplied sample/covariate/phenotype tables. Quantitative traits use rank-based inverse-normal transformation and linear regression; PheCodes use logistic regression. Models adjust for age, sex and PC1–PC10, with complete-case filtering. Bonferroni correction is applied within the proteomic, metabolomic and PheWAS result families.

**Inputs:** Matched UKB VCF, QC sample list, covariates, biomarkers and ICD-10 records. Set local paths in the runner. **Outputs:** Genotype tables and association summaries with effect estimates and corrected P values. UKB individual-level data require authorized access. The associations support functional prioritization of linked candidates.

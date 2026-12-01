# Haplotype blocks and local shared segments

Population-wide blocks are inferred with PLINK v1.90b7.2 using the Gabriel D′ confidence-interval definition, common markers at MAF ≥0.05 and a maximum block span of 10,000 kb. Compare SNP-only, SNP–indel and full SNP–indel–SV callsets using matching sample sets and coordinates.

The separate `hapblocker.R` analysis describes local segments shared by groups of haplotypes. Indels and SVs are recoded as biallelic markers for that analysis; its shared segments are distinct from PLINK population-wide blocks.

**Inputs:** Prepared phased VCFs and the appropriate unrelated-sample lists. **Outputs:** PLINK block intervals and local shared-segment summaries. Coverage comparisons exclude masked bases and merge overlapping intervals. [Repeat-mask sensitivity](repeat_sensitivity/README.md) tests how repeat-associated markers affect the inferred boundaries and span.

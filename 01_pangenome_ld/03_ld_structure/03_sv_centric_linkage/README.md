# Linkage between SVs and nearby small variants

This workflow measures how effectively common biallelic SVs are tagged by nearby short variants. PLINK calculates pairwise r² for SVs at MAF ≥0.01 and variants <50 bp over distances from 50 kb to 1 Mb.

Per-SV summaries retain the strongest nearby linkage and whether the SV falls within a PLINK-defined block. Weak linkage (maximum r² ≤0.4) and strong linkage (r² >0.8) are summarized by GIAB sequence context. Linked small variants are intersected with coordinate-harmonized GWAS Catalog and GTEx v10 alleles.

**Inputs:** Phased CHM13 VCFs, sample lists, block intervals, masks and GWAS/QTL annotations. **Outputs:** LD pairs, per-SV tagging/block summaries and functional-context overlaps. Set local input patterns in the supplied scripts. A linked association supports functional prioritization of the haplotype and its variants.

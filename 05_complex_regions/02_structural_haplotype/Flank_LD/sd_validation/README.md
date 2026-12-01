# Sd validation

Response-only segmental-duplication flanking-LD and SD/SCR overlap validation.
### SD/SCR Overlap Analysis

The overlap between SDs and SCRs is assessed using the following commands:

```bash
awk 'OFS="\t" {print $1,$2,$3;print $10,$11,$12}' chm13v2.0_segDups_2024.bed | sort -k1,1 -k2,2n | bedtools merge -i - > SD.merge.bed

bedtools coverage -a SCR.bed -b SD.merge.bed | grep -Ev "chrX|chrY" | cut -f4,5,8 | sort -k1,1 | join - <(sort -k1,1 SCR.length) | sed "s/ /\t/g" > draw.info

Rscript draw.R
```

### Flanking LD Analysis

Flanking linkage disequilibrium (LD) analysis is performed following the same procedure described in the [README.md](../README.md), using the provided **Run** examples.

## Revised response analysis

Response Fig. 6 compares SD/SCR overlap and median cross-flank SNP r² for autosomal SDs ≥10 kb. Use the same eligibility rules and 1,000 matched simple-region controls as the SCR median-r² analysis. Keep the target SD interval distinct from the surrounding SCR core and report valid-control counts and unevaluable loci. The included `draw.R` addresses SD/SCR overlap; the shared flanking-LD implementation supplies the linkage calculation.

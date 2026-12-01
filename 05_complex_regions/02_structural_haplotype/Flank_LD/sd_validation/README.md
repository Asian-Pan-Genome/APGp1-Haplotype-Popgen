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

Flanking linkage disequilibrium (LD) analysis is performed following the same procedure described in the [05_complex_regions/02_structural_haplotype/Flank_LD/README.md](../README.md), using the provided run examples.

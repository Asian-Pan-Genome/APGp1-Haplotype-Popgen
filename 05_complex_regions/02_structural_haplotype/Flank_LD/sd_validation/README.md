# Sd validation

Response-only segmental-duplication flanking-LD and SD/SCR overlap validation.

SD and SCR overlapping:
`awk 'OFS="\t" {print $1,$2,$3;print $10,$11,$12}' chm13v2.0_segDups_2024.bed | sort -k1,1 -k2,2n | bedtools merge -i - > SD.merge.bed
bedtools coverage -a SCR.bed -b SD.merge.bed | grep -Ev "chrX|chrY" | cut -f4,5,8 | sort -k1,1 | join - <(sort -k1,1 complex.length) | sed "s/ /\t/g" > draw.info
Rscript draw.R
`

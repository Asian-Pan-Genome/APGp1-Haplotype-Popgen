## PGR-TK based haplotype structrue identification
### Prerequisites
- [trf](https://github.com/Benson-Genomics-Lab/TRF)
- [PGR-TK](https://github.com/GeneDx/pgr-tk)
- [fxTools](https://github.com/hewm2008/FxTools)

### Workflow
For each collection of sequences in complex regions across samples, robust z-scores are calculated to identify outliers, and up to 10 outlier sequences are excluded. Simple repeats with sequence identity greater than 80% are also identified.
```
bash
trf ${complex}.fa 2 7 7 80 10 50 2000 -d -h
python3 filter_len.py ${complex}.fa.fai > long.ids
fxTools findgap ${complex}.fa | cut -f1 > gap.ids
cat long.ids gap.ids > exclude.ids
awk 'BEGIN{chr=""; repeat_counter=1; OFS="\t"} {if($1 == "Sequence:") {chr=$2; repeat_counter=1} else if(NF==15){print chr,$1-1,$2,chr"_repeat_"repeat_counter++,$3,$4,$6,$14,$15}}' ${comp}.rename.fa.2.7.7.80.10.50.2000.dat | bedtools sort -i - | awk '$7 >= 80' | grep -vf exclude.ids > all.fa.trf.bed
seqtk subseq ${complex}.fa <(grep ">" ${complex}.fa | sed "s/>//g" | awk '{print $1}' | grep -vwf exclude.ids ) > ${comp}.nogap.fa
samtools faidx ${comp}.nogap.fa
```

Next, [PGR-TK](https://github.com/GeneDx/pgr-tk) is applied to the resulting masked FASTA using various parameter combinations:
```bash
pgrtk.sh ${complex}.nogap 56 48 12 32 
pgrtk.sh ${complex}.nogap 31 20 12 32
pgrtk.sh ${complex}.nogap 17 10 8 32
pgrtk.sh ${complex}.nogap 56 48 12 16 
pgrtk.sh ${complex}.nogap 31 20 12 16
pgrtk.sh ${complex}.nogap 17 10 8 16
pgrtk.sh ${complex}.nogap 56 48 12 8
pgrtk.sh ${complex}.nogap 31 20 12 8
pgrtk.sh ${complex}.nogap 17 10 8 8
```
Finally, ```best_hap_getter.sh``` is used to obtain the final haplotype structure of this complex region.


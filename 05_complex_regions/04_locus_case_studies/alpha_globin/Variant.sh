winnowmap -k 9 -w 2 -t 10 -W repetitive_k9.txt -ax map-ont chr16.ref.fa dup.all.fa > check.sam
cut -f1 Bcheck.paf > ids
cat ids | while read a; do
  grep ${a} Bcheck.paf > temp.paf
  paftools.js call -L 100 -l 100 -f chr16.ref.fa -s ${a} temp.paf | bcftools view -Oz -o temp/${a}.vcf.gz
  bcftools index temp/${a}.vcf.gz -t
done
ls temp/ | grep -v "gz.tbi" | awk '{print "temp/"$1}' > vcf.list
bcftools merge -l vcf.list -Oz -o check.vcf.gz
bcftools index Bcheck.vcf.gz -t

bcftools view -r 'chr16:146499' check.vcf.gz > stop.vcf
bcftools view -r 'chr16:147523' check.vcf.gz > shift.vcf
grep -v "##" stop.vcf | awk '{for (i=1; i<=NF; i++)  {a[NR,i] = $i}} NF>p { p = NF } END {for(j=1; j<=p; j++) {str = a[1,j]; for(i=2; i<=NR; i++) {str = str "\t" a[i,j]}; print str}}' | awk 'NR > 9' | awk '$2 == "./."' | cut -f1 > noStop.ids
grep -v "##" shift.vcf | awk '{for (i=1; i<=NF; i++)  {a[NR,i] = $i}} NF>p { p = NF } END {for(j=1; j<=p; j++) {str = a[1,j]; for(i=2; i<=NR; i++) {str = str "\t" a[i,j]}; print str}}' | awk 'NR > 9' | awk '$2 == "./."' | cut -f1 > noShift.ids

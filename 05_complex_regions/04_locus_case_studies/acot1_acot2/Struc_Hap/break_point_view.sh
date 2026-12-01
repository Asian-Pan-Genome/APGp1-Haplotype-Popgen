winnowmap -m 10 -g 2000 -k 7 -w 1 -t 2 -ax map-ont -c --cs dup1.pon_ref.fa dup1.all.fa > check.sam
samtools view -S -b check.sam > check.bam
samtools sort check.bam -o check.sorted.bam
samtools index check.sorted.bam check.sorted.bam.bai

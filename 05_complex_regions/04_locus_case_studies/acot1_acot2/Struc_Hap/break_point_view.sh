winnowmap -m 10 -g 10 -k 7 -w 1 -t 2 -ax map-ont -c --cs dup2.ref.fa dup2.all.fa > check.sam
samtools view -S -b check.sam > check.bam
samtools sort check.bam -o check.sorted.bam
samtools index check.sorted.bam check.sorted.bam.bai

modkit pileup \
  dip.5mctag.filter.sorted.bam \
  methy_cg.bed.gz \
  --modified-bases 5mC \
  --cpg \
  --reference ./dip.fasta \
  --log ./modkit.log.txt \
  --bgzf

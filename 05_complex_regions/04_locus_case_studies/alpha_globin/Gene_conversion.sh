#!/bin/bash
chr="chr16"
comp="COMPLEX_1484"

bash run_gene_conversion_pipeline.sh \
  --haplotypes haplotypes.tsv \
  --assemblies assemblies.tsv \
  --region-fasta ${comp}.nogap.fa \
  --output-dir ./ \
  --window 500 \
  --step 200 \
  --threads 4

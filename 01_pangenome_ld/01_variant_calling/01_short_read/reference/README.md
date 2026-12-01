# Reference sequences

Supply the reference FASTA selected in the matching configuration, together with its BWA indexes, FASTA index and GATK sequence dictionary. `../scripts/00.prepare_reference.sh` provides the indexing stage.

The study's assembly-based comparisons use T2T-CHM13v2.0; GRCh38 is supported for reference comparisons. Large reference files are obtained separately. Use the identical FASTA for alignment, variant calling and normalization.

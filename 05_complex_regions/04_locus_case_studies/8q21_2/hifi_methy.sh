aligned_bam_to_cpg_scores \
    --bam "$bam_file" \
    --output-prefix "$output_prefix" \
    --model "$methy_freq_model" \
    --threads "$threads"

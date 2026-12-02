# Pedigree comparison stages

Set input paths in [config.sh](config.sh). `run_chr.sh chr22 OUTPUT_ROOT SAMPLE_LIST` runs strict evaluation, out-of-panel selection and isolated-flip classification for one chromosome.

| Script | Purpose |
| --- | --- |
| [01.ser_fer.sh](01.ser_fer.sh) | Build original-genotype eligibility, match phased heterozygotes and run WhatsHap for `ALL` and `IN_PANEL`. |
| [04.out_of_panel_ser_fer.sh](04.out_of_panel_ser_fer.sh) | Remove exact panel-catalogue alleles from matched `ALL` inputs and rerun WhatsHap. |
| [08.classify_flip_by_variant.py](08.classify_flip_by_variant.py) | Assign mixed-chain isolated flip centres to variant classes; `merge` pools chromosome counts within individuals. |
| [02.discordance.sh](02.discordance.sh) | Classify blockwise Hamming disagreement from completed WhatsHap outputs. |
| [04.summarize_discordance.py](04.summarize_discordance.py) | Aggregate completed blockwise class tables. |
| [07.recover_merge_discordance.py](07.recover_merge_discordance.py) | Collect or complete existing blockwise classifications, then merge. |
| [10.audit_sample_phase.py](10.audit_sample_phase.py) | Compare per-marker phase with informative parental transmissions. |
| [12.fix_C069_strict.py](12.fix_C069_strict.py) | Reconstruct the archived C069 comparison after its parental SV correction. |

[normalize_allele_case.awk](normalize_allele_case.awk) normalizes sequence-letter case without changing symbolic or breakend identifiers. [summarize_pairwise.awk](summarize_pairwise.awk) sums WhatsHap counts and recalculates rates. [classification](classification/README.md) contains shared variant and phase-block helpers.

Outputs are organized as `OUTPUT_ROOT/strict/chrN/SAMPLE/TRACK/`. Zero denominators remain `NA`; failed or incomplete units are listed in the summary coverage tables. Isolated-flip class assignment requires the full comparison to be covered by one common block.

For Slurm, [03.array.sbatch](03.array.sbatch) runs the SER/FER and blockwise-discordance stages for a chromosome/proband array. Submit with the absolute workflow directory, output root and mode as arguments; the array size is `22 × number_of_trios`. Run the out-of-panel and isolated-flip stages separately when using this array entry point.

The C069 reconstruction uses the archived study files and preserves previous outputs with an `.old` suffix for the downstream [archived-input reconstruction](../../04_matched_callset_rephasing/pedigree_reference/archived_input_repair/README.md). It is separate from a fresh cohort run. Run each Python script with `--help` for its input options.

# Variant and phase classification

`phase_utils.py` supplies exact-allele keys, variant classes, genotype eligibility and phase-block handling. `safe_dedup_phasing.py` collapses equivalent exact-allele copies and reports genotype/phase/class conflicts. `classify_matched_tsv.py` assigns blockwise disagreements from matched WhatsHap outputs.

The enclosing pedigree workflow first excludes the union of duplicate positions. These helpers preserve the distinction between blockwise Hamming disagreement and isolated-flip counts. Run each command-line utility with `--help` for its table and BCF inputs.

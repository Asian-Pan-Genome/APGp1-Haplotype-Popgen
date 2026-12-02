# Common-block and flip helpers

`phase_utils.py` handles exact alleles, variant classes and phase blocks. `safe_dedup_phasing.py` tracks equivalent or conflicting exact-allele copies. `flip_decomposition.py` classifies maximal switch runs on mixed-marker chains.

A maximal run of exactly two switches defines one isolated flip at its centre marker. Longer runs remain ambiguous. Both phase estimates are evaluated on the same common-block boundaries.

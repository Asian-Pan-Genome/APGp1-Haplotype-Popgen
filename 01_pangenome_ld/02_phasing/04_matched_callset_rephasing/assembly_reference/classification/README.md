# Phase and variant helpers

`phase_utils.py` defines allele keys, variant classes, genotype eligibility and phase-block handling. `safe_dedup_phasing.py` collapses equivalent exact-allele copies and records genotype/phase/class conflicts.

The enclosing assembly-relative workflow uses the stricter union-of-duplicate-positions exclusion before selecting heterozygotes. The helpers retain exact scaffold-allele exclusion and explicit missing-PS behavior.

# SV ancestral-state inference

These helpers support sequence-based comparison of human SV alleles with ape outgroups. Start from uniquely mapped 5-kb flanks and prepared human reference/alternative and chimpanzee, bonobo and gorilla sequences.

Align the sequences with MUSCLE and compare allele identities in the homologous interval. The study requires a high-identity allele (>80%) and low identity for the other allele (<20%) within an informative outgroup, followed by concordant ancestry across at least two outgroups.

`alelle_getter.py`, `idcheck.py` and `stat_via_muscle.py` support the prepared-sequence/identifier/alignment stages. Outputs are allele comparisons and ancestry assignments. Outgroup mapping and reference resources must be prepared separately; unresolved variants remain indeterminate.

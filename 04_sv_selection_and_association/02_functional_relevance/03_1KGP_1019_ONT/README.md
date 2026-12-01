# Population frequencies in the 1KGP long-read SV resource

This comparison locates candidate SVs in the 1,019-person 1KGP long-read callset and summarizes frequencies across its 26 populations. Matching accommodates differences in variant representation and retains both source and matched IDs.

**Inputs:** Candidate SVs, the long-read SV VCF and population sample lists. **Outputs:** Matched records and per-population frequency tables from `get_26_pop_sv_frqs_1kgp_ont.sh`.

These frequency data provide population context and locus-level representation checks. The formal independent selection test uses PanGenie-genotyped CHB/CEU/YRI data and is described in [independent replication](../../04_independent_replication/README.md).

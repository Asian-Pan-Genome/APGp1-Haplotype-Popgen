# Comparison with gnomAD SVs

This workflow measures representation of the final candidate SVs in [gnomAD v4.1](https://gnomad-public-us-east-1.s3.amazonaws.com/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz). Lift the CHM13 candidates to GRCh38, benchmark against the SV catalog with Truvari, and repeat with reference/alternative alleles swapped to account for reference-dependent representation.

**Inputs:** The final candidate VCF, CHM13-to-GRCh38 chain, reference FASTAs and gnomAD SV VCF. **Outputs:** Direct/swapped matching results and candidate-level presence/absence annotations from `sv_crossmap_and_benchmark_GnomAD.sh`.

The paper reports 209 of 378 candidates absent from gnomAD. Review unmatched records and retain allele/ID provenance before summarizing absence. Database representation and the matched-short-read [genotypability analysis](../../05_candidate_genotypability/README.md) measure different properties.

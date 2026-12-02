# 1kGP long-read SV frequencies

Retrieve population frequencies from the phased 1,019-individual 1kGP ONT SV resource for matched candidate alleles.

## Inputs and study settings

Use the release-v1.1 shapeit5-phased callset and population metadata from the source 1KG_ONT_VIENNA resource, together with representation-aware candidate matches.

## Analysis

Extract allele counts/frequencies across the 26 populations, retaining the actual called-haplotype denominator and ancestral/derived mapping.

Different resource representations were reconciled before comparing frequency or effect direction.

## Outputs

Resource-specific candidate IDs and population AF summaries, including locus-level reference-bias checks.

## Available files

| Script | Contents |
| --- | --- |
| [get_26_pop_sv_frqs_1kgp_ont.sh](get_26_pop_sv_frqs_1kgp_ont.sh) | population-frequency extraction |

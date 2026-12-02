# Statistical rephasing of fixed assembly genotypes

Hold assembly-derived genotypes constant while comparing native and statistically inferred phase. The assembly-relative analysis uses 160 individuals; the separate pedigree-relative analysis uses 136 probands.

| Directory | Reference and outputs |
| --- | --- |
| [assembly_reference](assembly_reference/README.md) | Native assembly phase; switch/flip rates and variant-class isolated flips. |
| [pedigree_reference](pedigree_reference/README.md) | Pedigree-informed phase; paired native/statistical comparisons on identical markers and blocks. |
| [hamming_concordance](hamming_concordance/README.md) | Additional blockwise Hamming concordance with its own duplicate policy. |
| [scripts](scripts/README.md) | Whole-genotype audit and fixed-genotype rephasing entry point. |

## Inputs and marker sets

Provide the native assembly callset, full statistically rephased callset, **actual scaffold BCF used in that phasing run**, complete panel allele catalogue and CHM13 genetic maps. The pedigree-relative analysis also uses the original pre-intersection `input/reference.bcf` and `input/raw.eligible.bcf` from the strict pedigree workflow.

Let `C` be the comparison's shared genotype-concordant, phased heterozygotes, `S` all exact alleles in the actual scaffold and `P` the complete panel allele catalogue.

| Marker set | Definition |
| --- | --- |
| `ALL_NON_SCAFFOLD` | `C` minus `S`. |
| `OUT_OF_PANEL` | `C` minus the union of `S` and `P`. |
| `IN_PANEL_NON_SCAFFOLD` | `C` intersect `P`, excluding `S`. |

Keys use CHROM/POS/REF/ALT. All scaffold alleles are excluded, including scaffold alleles absent from the reference panel or carrying unusable sample calls. Multiallelic catalogue ALT alleles are expanded for membership only.

## Workflow

1. Run the [whole-genotype audit](scripts/README.md) to establish unchanged genotype dosage, missingness and ploidy after rephasing.
2. Configure and run [assembly-relative evaluation](assembly_reference/README.md).
3. Run [pedigree-relative evaluation](pedigree_reference/README.md) using the assembly outputs and strict pedigree inputs.

Each marker set is scored independently on a mixed SNP–indel–SV chain. Sum chromosome counts within individuals before calculating the [shared metrics](../README.md#metrics). The two experiments have different references and eligible markers; their rates describe different comparisons. The pedigree comparison shares parental information with native assemblies.

Software: BCFtools, WhatsHap v2.8 and the Python packages in [requirements.txt](requirements.txt). New statistical phasing uses SHAPEIT5 v5.1.1. No additional region mask or cohort MAF filter is imposed by these evaluation modules. Set `MISSING_PS=chromosome` only for phases ligated across the whole chromosome without PS tags.

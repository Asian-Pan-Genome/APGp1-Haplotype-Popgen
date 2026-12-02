# Statistical rephasing of fixed assembly genotypes

Hold assembly-derived genotypes constant while comparing native and statistically inferred phase. The assembly-relative comparison uses 160 individuals. The pedigree-relative comparison uses 136 probands and evaluates both phases on identical markers and common phase blocks.

## Workflow

| Order | Directory | Operation |
| --- | --- | --- |
| 1 | [scripts](scripts/README.md) | Rephase the assembly callset with the actual scaffold and audit unchanged genotypes. |
| 2 | [assembly_reference](assembly_reference/README.md) | Prepare allele catalogues, exclude scaffold alleles and compare statistical phase with native assembly phase. |
| 3 | [../03_pedigree_concordance](../03_pedigree_concordance/README.md) | Generate the strict pedigree reference and original-genotype eligibility files. This branch can run independently of steps 1–2. |
| 4 | [pedigree_reference](pedigree_reference/README.md) | Combine the two upstream result trees, evaluate both assembly phases against pedigree phase, then summarize and plot. |

Existing completed outputs can be supplied at the relevant stage. The pedigree-relative workflow reads the assembly and strict pedigree results and runs new comparisons on their common markers; it does not rerun SHAPEIT5 or combine previously calculated rates.

## Inputs and marker sets

Provide native assembly genotypes, the full statistically rephased callset, the **actual scaffold BCF used in that phasing run**, the complete panel allele catalogue and CHM13 genetic maps. The pedigree-relative workflow also requires the pre-intersection `strict/chrN/SAMPLE/input/reference.bcf` and `input/raw.eligible.bcf` from the pedigree workflow. `ALL/reference.bcf` already carries restrictions imposed by the short-read comparison and is not the reference for this comparison.

Let `C` denote each comparison's shared genotype-concordant phased heterozygotes, `S` all exact alleles in the actual scaffold and `P` the complete panel allele catalogue.

| Marker set | Definition |
| --- | --- |
| `ALL_NON_SCAFFOLD` | `C` minus `S`. |
| `OUT_OF_PANEL` | `C` minus the union of `S` and `P`. |
| `IN_PANEL_NON_SCAFFOLD` | `C` intersect `P`, excluding `S`. |

Keys use CHROM/POS/REF/ALT. All scaffold alleles are excluded, including alleles absent from the panel or carrying unusable sample calls. Multiallelic catalogue ALT alleles are expanded for membership only. The pedigree-relative comparison additionally requires original complete heterozygous child genotypes in `raw.eligible.bcf` and refines phase blocks across all three phase sources.

Each marker set is scored independently on a mixed SNP–indel–SV chain. Chromosome counts are summed within individuals before calculating the [shared metrics](../README.md#metrics). The comparisons use different references and eligible markers. Pedigree-informed phase and native assemblies share parental information.

Software: BCFtools, WhatsHap v2.8 and the Python packages in [requirements.txt](requirements.txt). New statistical phasing uses SHAPEIT5 v5.1.1. No additional region mask or cohort MAF filter is imposed by the evaluation modules. Set `MISSING_PS=chromosome` only for ligated chromosome-wide phase without PS tags.

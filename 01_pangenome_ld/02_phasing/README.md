# Phasing comparisons

Scripts for comparing assembly-derived and statistically inferred haplotype phase on T2T-CHM13v2.0 autosomes. Each workflow specifies its reference phase and eligible markers.

| Directory | Analysis |
| --- | --- |
| [01_in_panel](01_in_panel/README.md) | Original shared-site short-read versus assembly comparison. |
| [02_out_of_panel](02_out_of_panel/README.md) | Original assembly-scaffold extension and overlap-site exclusion. |
| [03_pedigree_concordance](03_pedigree_concordance/README.md) | Compare assembly and short-read phase with pedigree-informed phase in 136 probands. |
| [04_matched_callset_rephasing](04_matched_callset_rephasing/README.md) | Rephase fixed assembly genotypes; evaluate against assembly-native or pedigree-informed phase. |
| [05_trio_hic_comparison](05_trio_hic_comparison/README.md) | Paired trio-informed and Hi-C assembly assessment in ten individuals. |

## Inputs and software

Provide indexed, normalized VCF/BCF callsets on CHM13v2.0. Set `APGP1_DATA_ROOT=/path/to/APGp1` and edit the module `config.sh` files, or override individual input paths through environment variables. The released [136-proband](01_in_panel/136.sample.child-01.list) and [160-individual](02_out_of_panel/160.sample.child-01.list) lists retain their original identifiers and order. Pedigree-based workflows also require a three-column `child father mother` file.

The principal workflows use BCFtools, SHAPEIT5 v5.1.1, WhatsHap v2.8 and Python 3. Install Python dependencies from the relevant `requirements.txt`. Original shared-site statistics also use base R.

Reference resources: [CHM13-native 1kGP panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/) and [CHM13 genetic maps](https://zenodo.org/records/14891074).

## Main analysis order

Prepare pedigree and short-read phases with `03_pedigree_concordance/upstream`, then run the strict pedigree comparison. Independently, rephase fixed assembly genotypes and run the assembly-relative comparison in `04_matched_callset_rephasing`. The pedigree-relative comparison then reads both result trees, matches the two assembly phases to the same pedigree reference and common blocks, and produces chromosome and per-individual comparisons. The [fixed-callset workflow](04_matched_callset_rephasing/README.md#workflow) lists these dependencies; the [pedigree-relative entry points](04_matched_callset_rephasing/pedigree_reference/README.md#run) cover input checks, comparison, summary and plotting.

## Metrics

The mixed-marker workflows in `03` and `04` evaluate SNPs, indels and SVs together. Let `N` denote covered markers, `P` assessed adjacent pairs, `S` all switches, `s` non-flip switches and `F` WhatsHap flip events, with `S = s + 2F`.

| Output field | Definition |
| --- | --- |
| `SER` | Total switch rate, `S/P`. |
| `nonflip_SER` | Non-flip switch rate, `s/P`. |
| `FER_per_variant` | Flip events per covered marker, `F/N`. |
| `isolated_FER` | Isolated flip centres divided by covered markers of the specified variant class. |
| `Hamming_rate` | Blockwise phase disagreements divided by covered markers, after allowing a whole-block haplotype-label swap. |

An isolated flip is a maximal run of exactly two consecutive switches; its centre marker determines the variant class. Sum chromosome counts within each individual before dividing. TSV rates are fractions; plots display percentages. Marker subsets are rescored separately, so their switch/flip counts are not additive.

The original scripts in `01` and `02` divide flip counts by assessed pairs. Their flip-rate columns therefore differ from `FER_per_variant` in the mixed-marker workflows.

Pedigree-informed phase and native assembly phase can share parental information. These comparisons measure pedigree concordance and do not provide an independent estimate of absolute phasing accuracy.

## Additional utility

[vcf_cor.py](vcf_cor.py) restores original haplotype orientation after imputation. It expects plain-text VCFs with unique variant IDs and GT-only sample fields; run `python3 vcf_cor.py --help` for options. This utility is separate from the concordance workflows above.

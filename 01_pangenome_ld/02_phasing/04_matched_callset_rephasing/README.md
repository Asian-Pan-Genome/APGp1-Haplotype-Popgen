# Fixed-callset statistical rephasing

Hold assembly-derived genotypes constant while comparing native and statistically inferred phase. The study considers 160 individuals against assembly-native phase and a separate 136-proband comparison against pedigree-informed phase.

## Inputs

Original and rephased assembly BCFs, the actual scaffold BCF, the CHM13-native reference panel, genetic maps and the sample list for each comparison. The pedigree comparison also requires the same pedigree reference for both phase estimates.

## Analysis

1. Scaffold statistical phasing at selected assembly-native sites. Check genotype dosage, missingness and ploidy across the full callset to establish that the comparison changes phase only.
2. Match exact alleles and exclude every allele used in the actual scaffold. Define all non-scaffold, in-panel non-scaffold and out-of-panel marker sets separately.
3. Compare genotype-concordant heterozygotes in compatible phase blocks. Use the same eligible markers for the native and statistical arms of the pedigree comparison.
4. Pool chromosome counts within individuals and calculate mixed-marker switch/flip metrics using the [shared definitions](../README.md#metrics).

## Outputs

Genotype-concordance checks and per-individual counts/rates for each reference and marker set. Keep assembly-relative and pedigree-relative results separate because their comparators and eligible markers differ. The [scaffold-extension scripts](../02_out_of_panel/README.md) describe the earlier implementation.

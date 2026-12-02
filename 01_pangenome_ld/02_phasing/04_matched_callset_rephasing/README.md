# Fixed-callset statistical rephasing

Hold assembly-derived genotypes constant while comparing native and statistically inferred phase (Supplementary Fig. 5; Response Fig. 3). Keep two experiments distinct: 160 individuals compared with assembly-native phase, and 136 probands with both phase estimates compared to the same pedigree reference.

## Inputs and study method

Use the original assembly BCF, rephased BCF, actual scaffold BCF, full CHM13-native panel, genetic maps and the experiment-specific sample list. The 136-proband comparison also needs the original pedigree reference and raw eligibility data before restrictions introduced by comparisons with other short-read methods.

Scaffold statistical rephasing with assembly-native phase at selected panel sites. Audit the whole-callset genotype dosage, missingness and ploidy to establish that the experiment changes phase only. Match exact alleles, exclude every actual scaffold allele, and evaluate genotype-concordant heterozygotes with compatible phase blocks. Keep all non-scaffold, in-panel non-scaffold and out-of-panel scopes distinct.

Calculate switch/flip and isolated-flip metrics on each scope’s mixed SNP–indel–SV marker chain. Require identical denominators for the native/statistical arms of the pedigree comparison. Aggregate original counts within individuals across chromosomes and report N, P, total/non-flip switches and flip counts with the resulting rates.

The approximately 0.78% assembly-relative and 1.38% pedigree-relative switch values are nonflip_SER. The corresponding statistical FER values are approximately 2.13% and 3.96%. They use different references/eligible marker sets and must not be substituted for one another. The experiment measures scaffold-conditioned disagreement or pedigree concordance, not independent absolute phasing accuracy.

## Availability

Documentation only: the expanded fixed-callset scripts, actual scaffold/genotype inputs and individual-level result snapshots are not included in this public directory. The [earlier scaffold-extension scripts](../02_out_of_panel/README.md) remain a separate historical implementation. Full-cohort genotype/scaffold audits must be run on locally authorized inputs.

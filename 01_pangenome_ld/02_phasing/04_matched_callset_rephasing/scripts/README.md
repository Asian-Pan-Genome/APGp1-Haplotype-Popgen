# Fixed-genotype audit and rephasing

`audit_fixed_genotypes.py` compares all source calls, including homozygous, missing and non-diploid genotypes. It allows phase swaps while checking genotype dosage, allele/record/sample order, ploidy and missing alleles. Optional scaffold/evaluated BCF inputs test marker-set disjointness.

From the parent analysis directory:

```bash
python3 scripts/audit_fixed_genotypes.py \
  --native /path/to/chr22.native.bcf --rephased /path/to/chr22.statistical.bcf \
  --chrom chr22 --expected-samples 160 --out /path/to/genotype_audit
```

`01.rephase_fixed_assembly_genotypes.sh` runs SHAPEIT5 with the supplied actual scaffold, indexes the result and runs the genotype audit:

```bash
THREADS=24 PHASE_COMMON=phase_common_static \
  bash scripts/01.rephase_fixed_assembly_genotypes.sh chr22 \
  /path/to/chr22.native.bcf /path/to/chr22.actual_scaffold.bcf \
  /path/to/maps/chr22.t2t.scaled.gmap.gz /path/to/rephased/chr22
```

The evaluation intersection alone cannot establish whole-callset genotype invariance. Supply the scaffold actually used in the original phase run when reproducing an existing experiment.

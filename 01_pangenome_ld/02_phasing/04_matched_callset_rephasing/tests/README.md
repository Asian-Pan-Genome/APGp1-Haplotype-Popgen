# Fixed-genotype audit check

From the parent analysis directory, run `python3 tests/test_fixed_genotypes.py` with pysam installed. The synthetic test permits phase swaps and verifies detection of changed missingness, changed ploidy and overlap between evaluated alleles and the actual scaffold.

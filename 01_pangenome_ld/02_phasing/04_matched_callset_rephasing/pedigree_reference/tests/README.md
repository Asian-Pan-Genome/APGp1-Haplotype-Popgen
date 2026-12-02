# Synthetic pedigree-relative checks

From the parent module directory:

```bash
python3 tests/test_integration.py --workdir /path/to/new_test_directory
```

The test runs two synthetic chromosomes and four individuals with real WhatsHap comparisons. It checks equal denominators, actual scaffold exclusion, original-genotype eligibility, phase-block refinement, isolated/ambiguous switch runs, count-weighted aggregation, paired tests, Holm correction and editable plots. Incomplete chromosome coverage is reported separately.

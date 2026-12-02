# Synthetic assembly-relative checks

From the parent module directory:

```bash
python3 tests/test_pipeline.py --workdir /path/to/new_test_directory
python3 tests/test_plots_v2.py
```

The workflow test checks exact marker sets, missing genotypes, duplicate positions, case normalization, multiallelic panel membership, scaffold exclusion, isolated SV flips and zero-denominator rates using BCFtools and WhatsHap v2.8. The plot test checks summary arithmetic, marker-set selection, editable output and coverage handling.

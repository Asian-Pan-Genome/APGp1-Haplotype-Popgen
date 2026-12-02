# Variant-class isolated-flip plots

`09.plot_flip_discordance.py` reads the per-individual tables produced by `08.classify_flip_by_variant.py merge`.

From the pedigree analysis directory:

```bash
python3 plots/isolated_flips/09.plot_flip_discordance.py \
  --summary-dir /path/to/summary --mode strict --metric isolated_FER \
  --tracks ALL IN_PANEL OUT_OF_PANEL --methods assembly panel_scaffold \
  -o /path/to/plots/isolated_flips
```

The denominator is the number of covered markers in each variant class. Mean and sample standard deviation describe the distribution across individuals. Outputs include SVG/PDF plots, individual values, coverage tables and paired tests. See `--help` for additional metrics and layouts.

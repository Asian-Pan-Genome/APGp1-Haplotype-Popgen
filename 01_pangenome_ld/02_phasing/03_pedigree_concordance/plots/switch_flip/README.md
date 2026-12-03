# Switch and flip-rate plots

`plot_switch_flip_rates.py` reads per-individual count summaries and plots non-flip switch rates and flips per covered marker. `phasing_plot_common.py` supplies shared plotting and paired statistics.

From the pedigree analysis directory:

```bash
python3 plots/switch_flip/plot_switch_flip_rates.py \
  --summary /path/to/summary/ser_fer.individual.strict.tsv \
  --mode strict --scopes ALL IN_PANEL OUT_OF_PANEL \
  --methods assembly panel_scaffold -o /path/to/plots/rates
```

Outputs include SVG/PDF plots, plotted individual values, descriptive statistics and paired Wilcoxon tests with the selected correction. The default coverage requirement is 22 chromosomes; `--min-chromosomes 1` supports a single-chromosome pilot. See `--help` for method, scope and layout options.

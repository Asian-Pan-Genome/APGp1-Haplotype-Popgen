# Switch/flip and blockwise-disagreement plots

`05.plot_ser_fer.py` reads per-individual count summaries and plots non-flip switch rates and flips per covered marker. `06.plot_discordance.py` reads the blockwise classification summaries. `phasing_plot_common.py` supplies shared plotting and paired statistics.

From the pedigree analysis directory:

```bash
python3 plots/switch_flip/05.plot_ser_fer.py \
  --summary /path/to/summary/ser_fer.individual.strict.tsv \
  --mode strict --scopes ALL IN_PANEL OUT_OF_PANEL \
  --methods assembly panel_scaffold -o /path/to/plots/rates
```

Outputs include SVG/PDF plots, plotted individual values, descriptive statistics and paired Wilcoxon tests with the selected correction. The default coverage requirement is 22 chromosomes; `--min-chromosomes 1` supports a single-chromosome pilot. See `--help` for method, scope and layout options.

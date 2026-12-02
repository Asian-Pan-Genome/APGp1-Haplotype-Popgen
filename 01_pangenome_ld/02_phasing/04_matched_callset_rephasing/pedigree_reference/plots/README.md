# Non-flip switch and flip-rate plots

[plot_switch_flip_rates.py](plot_switch_flip_rates.py) reads the pedigree-relative per-individual count summary and computes `nonflip_SER=s/P` and `FER_per_variant=F/N`. It writes editable SVG/PDF plots, individual values, descriptive statistics and paired tests.

Run from the parent `pedigree_reference` directory:

```bash
bash 03.plot_switch_flip_rates.sh \
  --summary /path/to/results_pedigree_comparison/latest_autosomes_report/ser_fer.individual.tsv \
  --outdir /path/to/plots/pedigree_comparison
```

Each point represents one individual. Error bars show mean ± sample standard deviation. Two-sided paired Wilcoxon tests use Holm correction over three marker sets × two metrics. Displaying fewer marker sets does not redefine that family. Run `python3 plots/plot_switch_flip_rates.py --help` for layout, scope and font options.

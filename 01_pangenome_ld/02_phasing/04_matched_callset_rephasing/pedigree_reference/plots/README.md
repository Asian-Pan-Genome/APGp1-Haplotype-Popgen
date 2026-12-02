# Non-flip switch and flip-rate plots

`plot_gz3_nonflip_fer.py` reads the pedigree-relative per-individual count summary and computes `nonflip_SER=s/P` and `FER_per_variant=F/N`. It writes editable SVG/PDF plots, individual values, descriptive statistics and paired tests.

```bash
bash 01.plot_gz3.sh --summary /path/to/report/ser_fer.individual.tsv \
  --outdir /path/to/plots
```

Each point represents one individual. Error bars show mean ± sample standard deviation. The two-sided paired Wilcoxon tests use Holm correction over the original six comparisons: three marker sets × two metrics. Displaying fewer marker sets does not redefine that family. See `--help` for layout, scope and font options.

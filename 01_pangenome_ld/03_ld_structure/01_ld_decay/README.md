# Population LD decay

Compare how LD declines with distance in assembly-derived and short-read callsets within the same population.

## Inputs

Autosomal VCFs on CHM13v2.0 and population-specific lists of unrelated samples. Use MAF ≥ 0.01 and identical sample and marker filters for paired comparisons.

## Workflow

1. Calculate LD with PopLDdecay v3.43 for each callset and population. The study uses a maximum distance of 100 kb and `OutType 2`.
2. Compare distance-bin summaries using the same bins and retain the underlying eligible-pair counts.
3. Display decay curves for the selected callsets or populations.

| Entry | Role |
| --- | --- |
| [popLDdecay.subset.sh](popLDdecay.subset.sh) | Calculation entry; accepts VCF, output directory, sample list and maximum distance in kb. |
| [plot_ld_decay.sh](plot_ld_decay.sh) | Compare callsets for one chromosome. |
| [plot_ld_decay_multi_pop.sh](plot_ld_decay_multi_pop.sh) | Compare datasets listed in `plot.file.full.list`. |

Additional utilities classify block-interior and boundary SVs ([classify.py](classify.py)) and display SV–small-variant LD against distance ([plot_kd.py](plot_kd.py)). Edit dataset and software paths in the wrappers before use. Plotting uses PopLDdecay's Perl/R utilities; the Python display utility uses pandas, matplotlib and seaborn.

## Outputs

Compressed PopLDdecay statistics, distance-bin summaries and LD-decay curves.

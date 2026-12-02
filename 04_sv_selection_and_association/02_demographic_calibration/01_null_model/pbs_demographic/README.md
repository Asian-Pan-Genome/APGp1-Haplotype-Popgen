# PBS neutral simulations

Generate neutral PBS distributions for assembly-derived CHA/OTH/AFR variants and a separate PanGenie CHB/CEU/YRI analysis. The focal branches are CHA and CHB, respectively.

The assembly analysis uses the [shared demographic model](../models/assembly/README.md), also used by the haplotype-statistic simulations. `ASM_DEMES_MODEL` selects its fitted YAML. PanGenie uses OutOfAfrica_3G09.

## Inputs

Observed PBS scores, SV VCFs and a recombination bedGraph. Assembly population lists are read from the shared model directory. Set data paths, environments and cluster settings in [config.sh](config.sh).

## Workflow

1. Prepare population lists and the recombination track, then annotate observed SVs with allele-frequency and recombination context (`00`, `04`).
2. Simulate neutral sites in 2-Mb blocks and calculate PBS separately for the assembly and PanGenie analyses (`05`, `06`). Array indices identify five recombination bins.
3. Merge neutral scores and calculate matched empirical P values with [07.merge_and_p.sh](07.merge_and_p.sh).

[submit_all.sh](submit_all.sh) schedules these stages through Slurm. Dependencies include BCFtools/HTSlib and Python with NumPy, pandas, pysam, demes, msprime and stdpopsim.

## Outputs

Annotated observed scores, neutral-site tables and empirical probabilities under `WORK`. Final tables are `assembly.PBS.empirical.p.tsv` and `pangenie.PBS.empirical.p.tsv`; [08.plot_pbs_diagnostics.sh](08.plot_pbs_diagnostics.sh) displays the corresponding diagnostics.

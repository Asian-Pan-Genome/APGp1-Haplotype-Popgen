# Pedigree-relative fixed-callset comparison

Compare native and statistically rephased assembly genotypes with the same strict pedigree-informed phase in 136 probands. Both estimates use identical eligible markers and refined common phase blocks.

## Inputs

Configure [config.sh](config.sh). `ASSEMBLY_RESULTS` points to the assembly-relative output root; `PEDIGREE_RESULTS` points to the pedigree output root containing `strict/`. The [136-proband list](inputs/136.probands.list) is included.

The comparator is `strict/chrN/SAMPLE/input/reference.bcf`, restricted by `input/raw.eligible.bcf`. The already intersected `ALL/reference.bcf` has additional short-read-method restrictions and is not the source for this experiment. Actual scaffold and panel membership files come from assembly preparation.

## Run

From this directory:

```bash
bash 01.run_chr.sh chr22 /path/to/results/pedigree_rephasing inputs/136.probands.list
# Repeat for chr1–22, then:
bash 02.merge_stats_plot.sh /path/to/results/pedigree_rephasing inputs/136.probands.list
bash plots/01.plot_gz3.sh \
  --summary /path/to/results/pedigree_rephasing/latest_autosomes_report/ser_fer.individual.tsv \
  --outdir /path/to/plots/pedigree_rephasing
```

For `sbatch`, export `GZ3_PACKAGE_DIR` as this directory's absolute path. The plotting wrapper similarly accepts `GZ3_PLOTS_DIR`. `ENV_SETUP` optionally names a shell file that activates the existing compute environment.

## Outputs and metrics

`gz3_pipeline.py` writes matched BCFs, common-block metadata, both WhatsHap comparisons and count/class tables under `strict/chrN/SAMPLE/SCOPE/`. `gz3_report.py` sums counts across chromosomes, records coverage and generates paired statistics. Complete reports are linked as `latest_autosomes_report/`.

The original report uses total `SER=S/P` and `FER_per_variant=F/N`. The [plotting module](plots/README.md) explicitly recalculates `nonflip_SER=s/P` and its paired tests. Its Holm family contains three marker sets × two metrics. Keep these metric-specific P values separate. Bootstrap intervals in the original report resample paired individuals 5,000 times with seed 20261029.

Set `MISSING_PS=chromosome` only for ligated chromosome-wide phase. No extra regional mask is imposed. Shared parental information makes this a pedigree-concordance comparison.

The [archived C069 input reconstruction](archived_input_repair/README.md) applies to previously corrected outputs. [Synthetic tests](tests/README.md) exercise matched markers, common blocks, counts and reporting.

# Assembly demographic model

Fit population sizes, split times and migration in an AFR,(CHA,OTH) model using the folded joint site-frequency spectrum (SFS). PBS and haplotype-based selection statistics share this model.

## Inputs and requirements

Use callable autosomal SNPs on CHM13v2.0 without MAF prefiltering, a BED mask defining the same callable sequence and the included [population lists](samples/): 99 CHA, 40 non-EAS/AFR (OTH) and 49 AFR individuals.

Set the SNP VCF, callable-mask and output paths in [00.config.sh](00.config.sh). Run in an environment containing BCFtools, bedtools, bgzip/tabix, Python with NumPy and [moments](https://momentsld.github.io/moments/), including its VCF and Demes inference interfaces.

## Workflow

| Entry | Analysis |
| --- | --- |
| [01.prepare_sfs.sh](01.prepare_sfs.sh) | Merge callable intervals, select biallelic SNPs and combine folded chromosome-level spectra. |
| [02.fit_model.sh](02.fit_model.sh) | Fit the population model for one run index, using the included [initial model](initial_model.yaml) and [optimization options](optimization_options.yaml). |
| [03.select_best_fit.sh](03.select_best_fit.sh) | Rank completed fits by finite log-likelihood and export the best model. |

The original settings are retained: 80 haploid chromosomes per population, mutation rate 1.25 × 10⁻⁸ per base per generation, zero initial-parameter perturbation and up to 5,000 optimization iterations. Each run uses seed `260823 + run_index + 1`; model times are in generations.

## Run

After editing the configuration and activating the analysis environment:

```bash
bash 01.prepare_sfs.sh
bash 02.fit_model.sh 0
bash 03.select_best_fit.sh
```

For Slurm, set `PARTITION` and `MOMENTS_RESTARTS` in the configuration, then run [04.submit_inference.sh](04.submit_inference.sh). It schedules SFS preparation, the fit array and best-fit selection in order. The default remains one optimization run.

To submit an additional range of run indices after SFS preparation, use [05.submit_fit_range.sh](05.submit_fit_range.sh) with `FIRST_INDEX LAST_INDEX`, then select the best fit after those jobs finish.

## Outputs

Under `WORK/assembly/`, the workflow writes the callable length, folded SFS, per-run model/parameter files and optimizer logs. Selected results are written to `moments/best/` as `best_fit.yaml`, `best_fit.tsv` and `all_restarts.tsv`.

The root [best_fit.yaml](best_fit.yaml), [best_fit.tsv](best_fit.tsv) and [all_restarts.tsv](all_restarts.tsv) record the study model used by PBS and haplotype-statistic simulations. Both simulation configurations default to the same root `best_fit.yaml`. To use a new fit, set `ASM_DEMES_MODEL` in both configurations to its selected YAML. Model optimization runs and neutral simulation replicates are separate stages.

# Locityper revision analyses

This workflow analyzes the APGp1+ and APGp1− evaluations, the matched-sample classification reproducibility experiment, and the controlled panel comparisons. It is separate from the original [Locityper genotyping and evaluation workflow](../README.md). Install the Python dependencies with `python -m pip install -r requirements.txt` and run the commands below from this directory.

## 1. Prepare and classify the full cohort

Prepare the APGp1+ and APGp1− evaluation files with the study's original metric construction. The population file is a two-column, headerless sample–superpopulation TSV. The matched EAS input is the original full-cohort list of 86 EAS individuals, one ID per line, not the controlled-panel test set.

```bash
python 01_prepare_locityper_metrics.py \
  --panel-plus-eval eval.ALL_260.all.csv \
  --panel-minus-eval eval.ALL_260.sub.csv \
  --sample-pop sample_pop.tsv --outdir work

python 02_classify_loci.py \
  --workdir work --sample-pop sample_pop.tsv \
  --matched-eas-samples matched_eas_86.txt --outdir full_cohort
```

The defaults are a QV cap of 45, a no-call cutoff of 10% in both panels for Locityper-refractory loci, and a median EAS ΔQV cutoff of 1 for separating Panel-saturated and Panel-responsive loci among the remaining loci. The revised classification comprises 3 refractory, 54 saturated and 211 responsive loci.

## 2. Evaluate classification reproducibility

```bash
python 04_reviewer7_matched_holdout.py \
  --workdir work --sample-pop sample_pop.tsv \
  --bootstrap 1000 --seed 42 --outdir reproducibility
```

The two non-overlapping subsets each contain 80 APGp1 EAS and 43 public non-EAS individuals. Output filenames retain the analysis labels `development` and `validation`; both refer to subsets in an internal reproducibility analysis. The nine settings combine no-call cutoffs of 2.5%, 5% and 10% with median EAS ΔQV cutoffs of 0.5, 1 and 2 at a QV cap of 45. The bootstrap reports label retention under both the selected setting and the nine-setting grid.

## 3. Estimate controlled effects and assign subclasses

Supply the 15 study evaluation files, named e.g. `BAL100.rep3.eval.csv`, for the five [controlled reference panels](../../01_pangenie/controlled_panels/README.md) in each of three replicates. Use the corrected BAL100 replicate 3 evaluation. The input files are tab-delimited despite their `.csv` suffix. The held-out metadata is a headered TSV with `sample` and `ancestry` columns for the same 20 individuals evaluated against each panel.

```bash
python 05_reviewer6_controlled_panels.py \
  --eval-dir controlled_evals --heldout-metadata heldout_samples.tsv \
  --qv-cap 45 --bootstrap 1000 --seed 42 --expected-replicates 3 \
  --outdir controlled_effects

python 07_finalize_locus_hierarchy.py \
  --classification full_cohort/full260_default_classification.tsv \
  --driver-attribution controlled_effects/locus_effects_all.tsv \
  --analysis-metadata controlled_effects/analysis_metadata.json \
  --outdir locus_hierarchy
```

The size contrast is BAL160 − BAL40. The ancestry contrast is oriented toward the ancestry-matched panel in each held-out group. The script resamples panel replicates and held-out individuals within each ancestry group. A positive effect is supported when its bootstrap 95% confidence interval lies above zero. Step 07 joins the effects to the revised full-cohort categories; only the 211 Panel-responsive loci are subclassified. Read the final subclass counts from `locus_hierarchy/panel_responsive_driver_counts.tsv`, not from the all-locus output of step 05.

## 4. Summarize local haplotype availability

```bash
python 08_reviewer6_haplotype_availability.py \
  --input-dir availability_inputs --outdir availability_summary
```

This step starts from precomputed controlled-panel availability tables: `haplotype_availability.qv_bins.tsv`, `haplotype_availability.overall.tsv`, `haplotype_availability.by_locus.tsv`, `panel_qc.tsv`, `heldout_qc.tsv` and `failed_loci.tsv`. Availability does not determine the subclasses in step 07.

Study sample lists, raw evaluations and precomputed availability tables are inputs and are not bundled. Test the analysis with `python -m pytest -q`.

<!-- directory-scaffold:start -->
## Directory navigation

- [tests/](tests/README.md)
- [Parent directory](../README.md)
- [Directory and task index](../../../docs/DIRECTORY_STRUCTURE.md)

<!-- directory-scaffold:end -->

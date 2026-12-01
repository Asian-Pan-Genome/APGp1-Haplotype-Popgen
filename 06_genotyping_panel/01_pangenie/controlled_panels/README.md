# Controlled reference-panel comparisons

This directory contains the PanGenie evaluation and plotting code for the controlled panel comparisons (Extended Data Fig. 6d–i). These comparisons are separate from the leave-one-out and genotype-filtering workflows in the [parent directory](../README.md).

## Design and inputs

The same 20 assembly-resolved individuals (10 East Asian [EAS] and 10 non-EAS) were excluded from all panels and genotyped with PanGenie v4.2.1. The panels were drawn from the remaining 249 individuals in the APGp1+ master panel. Each of three subsampling replicates has five conditions:

| Panel | EAS | Non-EAS | Total individuals |
|---|---:|---:|---:|
| BAL40 | 20 | 20 | 40 |
| BAL100 | 50 | 50 | 100 |
| BAL160 | 80 | 80 | 160 |
| EAS20 | 20 | 80 | 100 |
| EAS80 | 80 | 20 | 100 |

BAL40, BAL100 and BAL160 were nested within each replicate. BAL100 also serves as the 50% EAS comparison in the fixed-size series. The design yields 300 sample–panel runs.

Use the study's original sample lists or multiallelic panel VCFs for the 15 panels. Sample lists, short reads and VCFs are not included here. The held-out metadata is a tab-separated file with a header and columns named `sample` and `ancestry` (`EAS` or `non-EAS`). The master multiallelic VCF contains 269 biological individuals; the master biallelic VCF contains the same individuals and the `CN1v1` and `GRCh38` reference paths. All VCFs and context BEDs must use CHM13v2 coordinates.

## 1. Prepare the evaluation catalog once

The evaluator uses Python 3.10+ and the standard library. Use complete (not independently truncated) VCFs.

```bash
python3 pangenie_panel_eval.py prepare \
  --master-multi all_panel.vcf.gz \
  --master-bi all_panel.bi.vcf.gz \
  --heldout-tsv heldout_samples.tsv \
  --context-bed Easy=CHM13_easy.bed \
  --context-bed Low_mappability_and_SegDup=CHM13_alllowmapandsegdupregions.bed \
  --context-bed Other_difficult=CHM13_otherdifficult.bed \
  --catalog master_sv_catalog.sqlite
```

The catalog stores assembly-derived truth genotypes, autosomal DEL/INS/COMPLEX alleles of at least 50 bp, and allele counts and frequencies recalculated after excluding all held-out samples. Context BEDs must be sorted and non-overlapping within each file; contexts are assigned independently using at least 50% coverage of the VCF reference span.

## 2. Genotype and score each held-out sample against each panel

Follow the [PanGenie run and conversion workflow](../README.md#running-pangenie) with two distinct VCF inputs:

- **Indexing:** use the current replicate's panel-specific multiallelic VCF. Exclude the entire held-out set from each panel.
- **Post-genotyping conversion:** use the complete master biallelic VCF as the variant-ID and allele lookup for [`convert-to-biallelic.py`](https://bitbucket.org/jana_ebler/hprc-experiments/src/master/genotyping-experiments/workflow/scripts/convert-to-biallelic.py). Do not use a pruned panel-specific biallelic VCF for this lookup. The master VCF is not used for inference.

For a single sample (replace `SAMPLE_ID` and supply its converted calls):

```bash
mkdir -p summary
python3 pangenie_panel_eval.py evaluate \
  --catalog master_sv_catalog.sqlite \
  --panel-multi BAL100.rep1.vcf.gz \
  --call-bi SAMPLE_ID.pangenie.bi.vcf.gz \
  --sample SAMPLE_ID \
  --panel BAL100 --replicate 1 \
  --out summary/SAMPLE_ID.BAL100.rep1.summary.tsv
```

The primary metrics are panel representation of eligible non-reference truth alleles, exact recovery of their diploid ALT dosage, and non-reference F1 (ALT presence regardless of dosage). A non-reference truth allele is eligible if at least one individual in the full reference pool carries it. An eligible truth allele absent from a particular panel is not dropped from the representation or recovery denominator. The evaluator also emits a `GQ>=200` diagnostic, separate from the unfiltered results used for the figures.

## 3. Plot the controlled comparisons

With Matplotlib and Arial installed, bundle the 300 run summaries and plot the unfiltered metrics:

```bash
tar -czf summary.tar.gz summary/
python3 plot_pangenie_controlled_panels.py \
  --input summary.tar.gz --replicates 1 2 3 --output-dir figures
```

The script produces an overall PDF and three PDFs stratified by SV class, allele frequency and genomic context. Each point shows the mean for a held-out individual across panel replicates; bars span the replicate minimum and maximum.

## Test the evaluator

```bash
python3 -m unittest discover -s tests -v
```

<!-- directory-scaffold:start -->
## Directory navigation

Revision task IDs: `T051`.

- [tests/](tests/README.md)
- [Parent directory](../README.md)
- [Directory and task index](../../../docs/DIRECTORY_STRUCTURE.md)

<!-- directory-scaffold:end -->

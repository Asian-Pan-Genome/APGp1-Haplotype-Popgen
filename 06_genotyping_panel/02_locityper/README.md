# Locityper genotyping and panel evaluation

This workflow uses Locityper v1.0.0 to genotype 268 challenging medically relevant genes (CMRGs) on T2T-CHM13. The APGp1+ and APGp1− panels show how genotyping changes after adding APGp1 haplotypes. Controlled panels then separate the effects of panel size and ancestry composition.

Run the commands from this directory with Locityper, Jellyfish and Python installed. Install the Python analysis dependencies with `python -m pip install -r panel_evaluation/requirements.txt`. The accuracy scripts also use `tqdm` and the `common.py` and `gt_dist.py` modules from [Locityper's extra scripts](https://github.com/tprodanov/locityper/tree/main/extra); make the modules available on `PYTHONPATH`. Study sample lists, reads, VCFs and evaluation tables are inputs and are not bundled.

## 1. Build a reference panel

Use the CHM13v2 reference, a multiallelic panel VCF and the target-locus BED file. Repeat panel construction for each reference panel used below.

```bash
jellyfish count --canonical --lower-count 2 --out-counter-len 2 --mer-len 25 --threads 32 --size 3G --output counts.jf CHM13v2.fasta
locityper add -d db -v input.multi.vcf.gz -r CHM13v2.fasta -j counts.jf -L chm13v2.0_RefSeq_Liftoff_v5.1.CMRG.bed --threads 32 -e 300k
```

## 2. Genotype and evaluate each panel

For each sample, preprocess paired-end reads and infer a haplotype pair at each target locus. Replace `SAMPLE_ID` and the input read paths as needed.

```bash
sample=SAMPLE_ID
mkdir -p "$sample"
locityper preproc -i "$sample.R1.fq.gz" "$sample.R2.fq.gz" -r CHM13v2.fasta -j counts.jf -o "$sample/bg" --threads 16
locityper genotype -i "$sample.R1.fq.gz" "$sample.R2.fq.gz" -d db -p "$sample/bg" -o "$sample/gts" --threads 16
```

Collect the per-sample calls and compare the inferred haplotypes with assembly-derived truth. Here, `samples.list` contains one sample ID per line.

```bash
python into_csv.py -I <(while read -r sample; do printf '%s/gts/\t%s\n' "$sample" "$sample"; done < samples.list) -o summary.csv
python eval_accuracy.py -i summary.csv -d db/ -a 'db/loci/{}/haplotypes.paf.gz' -o eval.csv
```

### Measure haplotype availability

Haplotype availability measures how closely the reference panel represents a target haplotype, independently of the short-read genotype call. To estimate availability for an APGp1 panel from an existing locus database and target genotypes:

```bash
python locityper_haplotype_availability_pipeline.py \
  --loci-bed chm13v2.0_RefSeq_Liftoff_v5.1.CMRG.bed \
  --samples samples.list --genotypes hprc_hgsvc.genotypes.txt --db-dir db \
  --output haplotype_availability.summary.tsv \
  --raw-output haplotype_availability.raw.tsv \
  --gt-dist gt_dist.new.py --num-processes 32
```

## 3. Compare the full reference panels

Use the full-cohort evaluations from step 2 to classify loci by genotyping performance. Supply a headerless two-column sample–superpopulation TSV and the study's matched set of 86 East Asian (EAS) individuals, one ID per line.

### Classify loci

```bash
python panel_evaluation/01_prepare_locityper_metrics.py \
  --panel-plus-eval eval.ALL_260.all.csv --panel-minus-eval eval.ALL_260.sub.csv \
  --sample-pop sample_pop.tsv --outdir work

python panel_evaluation/02_classify_loci.py \
  --workdir work --sample-pop sample_pop.tsv \
  --matched-eas-samples matched_eas_86.txt --outdir full_cohort
```

QV is a Phred-like measure of sequence agreement. For classification, cap QV at 45 and calculate ΔQV as QV(APGp1+) − QV(APGp1−). Assign loci with at least 10% no-calls in both leave-one-out panels to Locityper-refractory under the tested panels. Among the remaining loci, a median EAS ΔQV of at most 1 defines Panel-saturated loci, and a value above 1 defines Panel-responsive loci. The classification is written to `full_cohort/full260_default_classification.tsv`.

### Check classification reproducibility

Apply the same rules to two non-overlapping subsets, each with 80 APGp1 EAS and 43 public non-EAS individuals. Assess agreement across nine settings (three no-call thresholds × three ΔQV cutoffs at QV cap 45) and estimate label retention by resampling individuals within ancestry groups.

```bash
python panel_evaluation/04_reviewer7_matched_holdout.py \
  --workdir work --sample-pop sample_pop.tsv \
  --bootstrap 1000 --seed 42 --outdir reproducibility
```

Files prefixed `development` and `validation` describe the two sample subsets, not an independent external validation.

## 4. Separate panel-size and ancestry-composition effects

Use the [shared controlled-panel design](../README.md#controlled-reference-panel-comparisons): five panels per replicate, three replicates, and the same 20 individuals held out of every panel. Supply 15 tab-delimited evaluation files named as `BAL100.rep3.eval.csv`, using the corrected BAL100 replicate 3 evaluation. The held-out metadata is a TSV with `sample` and `ancestry` columns. This cohort is distinct from the matched set used to compute median EAS ΔQV in step 3.

### Estimate genotyping effects

Compare BAL160 with BAL40 at fixed ancestry composition. At fixed panel size, compare EAS80 with EAS20 for EAS test genomes and reverse the contrast for non-EAS test genomes so positive effects always indicate a benefit from ancestry matching. Bootstrap intervals account for panel replicates and held-out individuals. A positive effect is supported when its 95% confidence interval lies above zero.

```bash
python panel_evaluation/05_reviewer6_controlled_panels.py \
  --eval-dir controlled_evals --heldout-metadata heldout_samples.tsv \
  --qv-cap 45 --bootstrap 1000 --seed 42 --expected-replicates 3 \
  --outdir controlled_effects

python panel_evaluation/07_finalize_locus_hierarchy.py \
  --classification full_cohort/full260_default_classification.tsv \
  --driver-attribution controlled_effects/locus_effects_all.tsv \
  --analysis-metadata controlled_effects/analysis_metadata.json \
  --outdir locus_hierarchy
```

The first command estimates effects for all loci. The second combines those estimates with the full-cohort classification and reports supported size and ancestry effects among the Panel-responsive loci in `locus_hierarchy/panel_responsive_driver_counts.tsv`.

### Summarize haplotype availability across the controlled panels

This step reads precomputed controlled-panel tables, not the single-panel summary from step 2. Supply `haplotype_availability.qv_bins.tsv`, `haplotype_availability.overall.tsv`, `haplotype_availability.by_locus.tsv`, `panel_qc.tsv`, `heldout_qc.tsv` and `failed_loci.tsv` in the input directory. Availability describes panel representation and is not used to assign the genotyping-effect subclasses.

```bash
python panel_evaluation/08_reviewer6_haplotype_availability.py \
  --input-dir availability_inputs --outdir availability_summary
```

Run the panel evaluation tests with `python -m pytest -q panel_evaluation/tests`.

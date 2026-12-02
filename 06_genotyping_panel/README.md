# Genotyping Panels and Targeted Genotyping

This directory evaluates how reference-panel size and ancestry composition affect genome-wide SV genotyping with PanGenie and targeted genotyping with Locityper. This README contains the combined workflows, inputs and evaluation definitions for all subdirectories.

## Overview

| Reference panel | Composition |
| --- | --- |
| APGp1+ | APGp1, HPRCy1 and HGSVC3 haplotypes |
| APGp1− | HPRCy1 and HGSVC3 haplotypes |

PanGenie v4.2.1 genotypes 449 1KGP and 824 HGDP samples. Locityper v1.0.0 evaluates 160 APGp1 and 100 public samples at 268 challenging medically relevant genes (CMRGs); five of the original 273 genes are absent from the CHM13 reference. Both tools also use the shared controlled-panel design below.

Coordinates refer to T2T-CHM13v2.0. Reads, VCFs, reference sequences and study sample lists are supplied separately; see [study resources and access](../README.md#data-access). Each command section names its working directory. Shell examples use Bash.

### 1. PanGenie Genotyping

#### Index, genotype and convert

Work from `01_pangenie/`. The workflow is adapted from the [HGSVC3 genotyping pipeline](https://github.com/eblerjana/hgsvc3/tree/main/experiments/genotyping). Obtain its helper scripts, including `variant-statistics.py` and `analysis-stepwise.py`, and the [biallelic conversion helper](https://bitbucket.org/jana_ebler/hprc-experiments/src/master/genotyping-experiments/workflow/scripts/convert-to-biallelic.py).

Build an index from the panel's multiallelic bubble VCF, genotype each sample, and convert calls to the matching biallelic allele representation. The APGp1− bubble VCF is available from the [HPRCy1/HGSVC3 graph release](https://s3-us-west-2.amazonaws.com/human-pangenomics/pangenomes/scratch/2024_02_23_minigraph_cactus_hgsvc3_hprc/hgsvc3-hprc-2024-02-23-mc-chm13.vcf.gz).

```bash
singularity run -B "$PWD:$PWD" pangenie.sif PanGenie-index \
  -v input.multi.vcf -r CHM13v2.fasta -t 32 -o index

sample=SAMPLE_ID
singularity run -B "$PWD:$PWD" pangenie.sif PanGenie \
  -f index -i "$sample.fq" -s "$sample" -o "$sample.pangenie" -j 16 -t 16
bgzip -f -@16 "$sample.pangenie_genotyping.vcf"
tabix -f -@16 "$sample.pangenie_genotyping.vcf.gz"
zcat "$sample.pangenie_genotyping.vcf.gz" \
  | python3 convert-to-biallelic.py input.bi.vcf CHM13v2.fasta \
  | bcftools sort -Oz -o "$sample.pangenie.bi.vcf.gz"
```

Collect and merge per-sample VCFs with BCFtools. The controlled-panel experiment uses a different conversion lookup, specified below.

#### Leave-one-out and genotype filtering

Leave one sample out of the reference panel, genotype its reads and compare calls with assembly-derived truth. Exclude alleles private to the held-out sample. Prepare complex-bubble intervals with the upstream `variant-statistics.py` helper and their biallelic complement with BEDtools before running the supplied LOO wrapper.

```bash
bash run_pangenie_loo_clean.sh sample.list
bash prepare_for_SVM.sh
python3 analysis-stepwise.py -t summary_bi_all.tsv -o plot_bi_all -n 20 --regression-only
python3 analysis-stepwise.py -t plot_bi_all_regression.tsv -o plot_bi_all -n 20 --plot-only
```

The SVR-based filtering uses `gq_fail=20` for the 1,273-sample cohort. Summaries include weighted genotype concordance by SV class in biallelic and multiallelic bubbles, allele-frequency agreement and heterozygosity relative to HWE expectations. Reported AF correlations are 0.980 for deletions and 0.977 for insertions/other SVs. Outputs include biallelic calls, LOO comparisons and genotype-filtering summaries.

### 2. Locityper Genotyping for Target Loci

#### Build, genotype and evaluate

Work from `02_locityper/`. Build each panel from the CHM13 reference, multiallelic VCF and target BED, then infer a haplotype pair for each sample. The accuracy helpers also need `tqdm`, `common.py` and `gt_dist.py` from [Locityper's extra scripts](https://github.com/tprodanov/locityper/tree/main/extra) on `PYTHONPATH`.

```bash
jellyfish count --canonical --lower-count 2 --out-counter-len 2 \
  --mer-len 25 --threads 32 --size 3G --output counts.jf CHM13v2.fasta
locityper add -d db -v input.multi.vcf.gz -r CHM13v2.fasta -j counts.jf \
  -L chm13v2.0_RefSeq_Liftoff_v5.1.CMRG.bed --threads 32 -e 300k

sample=SAMPLE_ID
mkdir -p "$sample"
locityper preproc -i "$sample.R1.fq.gz" "$sample.R2.fq.gz" \
  -r CHM13v2.fasta -j counts.jf -o "$sample/bg" --threads 16
locityper genotype -i "$sample.R1.fq.gz" "$sample.R2.fq.gz" \
  -d db -p "$sample/bg" -o "$sample/gts" --threads 16

python into_csv.py \
  -I <(while read -r sample; do printf '%s/gts/\t%s\n' "$sample" "$sample"; done < samples.list) \
  -o summary.csv
python eval_accuracy.py -i summary.csv -d db/ \
  -a 'db/loci/{}/haplotypes.paf.gz' -o eval.csv
```

Evaluation permutes predicted and true haplotype pairs to minimize sequence divergence. Discard calls with weighted distance >30, or with both >1,000 unexplained reads and >20% unexplained reads. Compare APGp1+, APGp1− and their leave-one-out panels. Inputs are locus databases, reads and assembly truth; outputs are per-sample calls and locus-level sequence-agreement QVs.

#### Full-cohort classification

Use the full-cohort evaluation tables, a headerless two-column sample–superpopulation TSV and the matched list of 86 EAS individuals. This EAS list is distinct from the 20 controlled-panel test genomes.

```bash
python panel_evaluation/01_prepare_locityper_metrics.py \
  --panel-plus-eval eval.ALL_260.all.csv --panel-minus-eval eval.ALL_260.sub.csv \
  --sample-pop sample_pop.tsv --outdir work
python panel_evaluation/02_classify_loci.py \
  --workdir work --sample-pop sample_pop.tsv \
  --matched-eas-samples matched_eas_86.txt --outdir full_cohort
```

Cap QV at 45 and define ΔQV = QV(APGp1+) − QV(APGp1−). Apply the no-call rule first, then classify the remaining loci by median EAS ΔQV:

| Category | Definition | Loci |
| --- | --- | ---: |
| Locityper-refractory under the tested panels | ≥10% no-calls in both LOO panels | 3 |
| Panel-saturated | Median EAS ΔQV ≤1 among remaining loci | 54 |
| Panel-responsive | Median EAS ΔQV >1 among remaining loci | 211 |

The classification is written to `full_cohort/full260_default_classification.tsv`. Fold error reduction is divergence(APGp1−)/divergence(APGp1+); a value >1 indicates improved sequence agreement.

#### Classification reproducibility

Split 160 APGp1 EAS individuals into two groups of 80 and 86 public non-EAS individuals into stratified groups of 43. Exclude 14 public EAS individuals whose QVs use a different metric construction. These development/validation labels denote sample subsets within the study.

```bash
python panel_evaluation/04_matched_holdout.py \
  --workdir work --sample-pop sample_pop.tsv \
  --bootstrap 1000 --seed 42 --outdir reproducibility
```

Evaluate nine settings: no-call cutoffs of 2.5%, 5% and 10%, crossed with ΔQV cutoffs of 0.5, 1 and 2 at QV cap 45. Outputs include subset labels, confusion matrices, overall agreement, Cohen's κ, macro-F1 and per-locus threshold/sampling/joint retention from 1,000 stratified bootstrap resamples.

#### Haplotype availability

Availability measures how closely an eligible reference haplotype represents a target, independently of its short-read genotype call. Sequence divergence is edit distance divided by alignment length, expressed as a Phred-like QV. For a single-panel database:

```bash
python locityper_haplotype_availability_pipeline.py \
  --loci-bed chm13v2.0_RefSeq_Liftoff_v5.1.CMRG.bed \
  --samples samples.list --genotypes hprc_hgsvc.genotypes.txt --db-dir db \
  --output haplotype_availability.summary.tsv \
  --raw-output haplotype_availability.raw.tsv \
  --gt-dist gt_dist.new.py --num-processes 32
```

## Controlled Reference-Panel Comparisons

### Shared panel design

Hold out the same 20 assembly-resolved diploid individuals—10 EAS and 10 non-EAS—from every donor panel for both genotypers. Use three independently subsampled panel replicates from the eligible pool. Panel sizes count diploid individuals, with two haplotypes per person.

| Panel | EAS | Non-EAS | Total |
| --- | ---: | ---: | ---: |
| BAL40 | 20 | 20 | 40 |
| BAL100 | 50 | 50 | 100 |
| BAL160 | 80 | 80 | 160 |
| EAS20 | 20 | 80 | 100 |
| EAS80 | 80 | 20 | 100 |

BAL40/BAL100/BAL160 are nested within each replicate and isolate panel size at 50:50 ancestry. EAS20/BAL100/EAS80 isolate ancestry composition at fixed size; BAL100 also serves as EAS50. Retain donor/test IDs, ancestry, replicate and sampling seed in the run manifest.

Supply the original 15 panel memberships or multiallelic VCFs and held-out metadata with `sample` and `ancestry` (`EAS`/`non-EAS`) columns. The sampling script, frozen membership manifests and seeds are not bundled. Both genotypers must receive the same panels and test genomes.

### Controlled PanGenie evaluation

Work from `01_pangenie/controlled_panels/`. In this experiment, the master multiallelic VCF contains 269 biological individuals: 20 held out and 249 eligible donors. The master biallelic VCF additionally includes `CN1v1` and `GRCh38` reference paths. Use complete CHM13-coordinate VCFs.

Prepare the catalog once. It stores autosomal DEL/INS/COMPLEX alleles ≥50 bp, assembly truth and allele frequencies recalculated after excluding all held-out samples. Context BEDs must be sorted and non-overlapping within each file; each context is assigned independently at ≥50% coverage of the VCF reference span.

```bash
python3 pangenie_panel_eval.py prepare \
  --master-multi all_panel.vcf.gz --master-bi all_panel.bi.vcf.gz \
  --heldout-tsv heldout_samples.tsv \
  --context-bed Easy=CHM13_easy.bed \
  --context-bed Low_mappability_and_SegDup=CHM13_alllowmapandsegdupregions.bed \
  --context-bed Other_difficult=CHM13_otherdifficult.bed \
  --catalog master_sv_catalog.sqlite
```

For inference, index the replicate's panel-specific multiallelic VCF, excluding the entire held-out set. For post-genotyping conversion, use the **complete master biallelic VCF** as the ID/allele lookup; it is not used for inference. Score each sample–panel run:

```bash
mkdir -p summary
python3 pangenie_panel_eval.py evaluate \
  --catalog master_sv_catalog.sqlite --panel-multi BAL100.rep1.vcf.gz \
  --call-bi SAMPLE_ID.pangenie.bi.vcf.gz --sample SAMPLE_ID \
  --panel BAL100 --replicate 1 \
  --out summary/SAMPLE_ID.BAL100.rep1.summary.tsv
```

Report panel representation, exact diploid ALT-dosage recovery and dosage-independent non-reference F1 separately. A non-reference truth allele is eligible if carried in the full non-test reference pool. Keep eligible alleles absent from a particular panel in the representation/recovery denominator. The optional `GQ>=200` diagnostic is separate from the unfiltered figure metrics and from the cohort's SVR `gq_fail` setting.

The 20 samples ×15 panels yield 300 summaries. Plot their unfiltered metrics with Matplotlib and Arial:

```bash
tar -czf summary.tar.gz summary/
python3 plot_pangenie_controlled_panels.py \
  --input summary.tar.gz --replicates 1 2 3 --output-dir figures
```

Outputs are overall and SV-class, frequency and context PDF summaries. Points show individual means across panel replicates; bars span replicate minima and maxima.

### Controlled Locityper effects

Work from `02_locityper/`. Supply 15 tab-delimited evaluation files such as `BAL100.rep3.eval.csv`, including the corrected BAL100 replicate 3 table, plus the shared held-out metadata.

Compare BAL160 with BAL40 at fixed ancestry composition. Compare EAS80 with EAS20 for EAS test genomes and reverse the contrast for non-EAS genomes, so positive effects indicate ancestry-matching benefits. Bootstrap across panel replicates and held-out individuals; support requires the 95% interval above zero.

```bash
python panel_evaluation/05_controlled_panels.py \
  --eval-dir controlled_evals --heldout-metadata heldout_samples.tsv \
  --qv-cap 45 --bootstrap 1000 --seed 42 --expected-replicates 3 \
  --outdir controlled_effects
python panel_evaluation/07_finalize_locus_hierarchy.py \
  --classification full_cohort/full260_default_classification.tsv \
  --driver-attribution controlled_effects/locus_effects_all.tsv \
  --analysis-metadata controlled_effects/analysis_metadata.json \
  --outdir locus_hierarchy
```

Estimate effects for all loci before combining them with the full-cohort classification. Among 211 Panel-responsive loci, 46 support size effects only, 8 ancestry effects only and 56 both; 101 are unresolved. Outputs include paired effects, bootstrap intervals, completeness metadata and `panel_responsive_driver_counts.tsv`.

### Controlled haplotype availability

Still in `02_locityper/`, summarize the precomputed three-replicate availability tables: `haplotype_availability.qv_bins.tsv`, `haplotype_availability.overall.tsv`, `haplotype_availability.by_locus.tsv`, `panel_qc.tsv`, `heldout_qc.tsv` and `failed_loci.tsv`.

```bash
python panel_evaluation/08_haplotype_availability.py \
  --input-dir availability_inputs --outdir availability_summary
```

These inputs differ from the single-panel summary above. Outputs describe panel representation across samples, loci and QV bins. Availability is separate from genotyping accuracy and does not assign the genotyping-effect subclasses.

## Software

PanGenie needs its container/binary, BCFtools/HTSlib, BEDtools, SAMtools and upstream helper scripts. The controlled evaluator uses Python 3.10+ and the standard library; plotting additionally requires Matplotlib and Arial. Locityper needs Jellyfish, Python and its upstream extra-script dependencies.

From `06_genotyping_panel/`, install the Locityper analysis requirements:

```bash
python -m pip install -r 02_locityper/panel_evaluation/requirements.txt
```

### Checks

Run the supplied evaluator checks from `06_genotyping_panel/`:

```bash
python3 -m unittest discover -s 01_pangenie/controlled_panels/tests -v
python -m pytest -q 02_locityper/panel_evaluation/tests
```

These checks use synthetic fixtures and do not rerun genotyping or validate the study cohort. Candidate short-read recovery and independent CHB/CEU/YRI selection replication retain their own eligibility rules and denominators; see the [SV-selection workflows](../04_sv_selection_and_association/README.md).

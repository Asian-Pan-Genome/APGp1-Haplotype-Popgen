# Pedigree-relative fixed-callset comparison

Compare native and statistically rephased assembly genotypes with the same strict pedigree-informed phase in 136 probands. Both estimates use identical eligible markers and common phase blocks.

## Inputs

Configure [config.sh](config.sh). Set `ASSEMBLY_RESULTS` to the output of [assembly-relative evaluation](../assembly_reference/README.md) and `PEDIGREE_RESULTS` to the output of [pedigree evaluation](../../03_pedigree_concordance/README.md), at the level containing `strict/`. The [136-proband list](inputs/136.probands.list) is included.

| Upstream output | Files used |
| --- | --- |
| Assembly comparison | `assembly/chrN/SAMPLE/ALL_NON_SCAFFOLD/{reference,statistical}.bcf`, run metadata and completion marker. |
| Assembly preparation | `prepared/chrN/{panel.sites,scaffold.sites}.bcf`, excluded duplicate positions and source manifest. |
| Strict pedigree comparison | `strict/chrN/SAMPLE/input/{reference,raw.eligible}.bcf`, raw/trio duplicate-position lists, run metadata and completion marker. |

The pedigree reference comes from `input/reference.bcf`. The already intersected `ALL/reference.bcf` includes restrictions from the short-read methods. This workflow matches exact alleles across the two assembly phases, pedigree phase and original eligible child genotypes, excludes scaffold alleles and the union of relevant duplicate positions, and scores each [marker set](../README.md#inputs-and-marker-sets) independently.

## Run

Run from this directory after completing both upstream workflows:

```bash
export ASSEMBLY_RESULTS=/path/to/results/assembly
export PEDIGREE_RESULTS=/path/to/results/pedigree
outroot=/path/to/results_pedigree_comparison
samples="$PWD/inputs/136.probands.list"

bash 00.check_upstream_inputs.sh chr22 "$samples"
for i in {1..22}; do
  bash 01.compare_pedigree_phase.sh "chr${i}" "$outroot" "$samples"
done
bash 02.summarize_pedigree_comparison.sh "$outroot" "$samples"
bash 03.plot_switch_flip_rates.sh \
  --summary "$outroot/latest_autosomes_report/ser_fer.individual.tsv" \
  --outdir "$outroot/plots_nonflip"
```

For Slurm, export `PEDIGREE_COMPARISON_DIR="$PWD"` and submit `01.compare_pedigree_phase.sh` once per chromosome with the same arguments. Submit `02.summarize_pedigree_comparison.sh` after all chromosome jobs finish. `ENV_SETUP` optionally names a shell file that activates the existing compute environment.

## Scripts and outputs

| Stage | Entry point | Implementation |
| --- | --- | --- |
| 00 | [00.check_upstream_inputs.sh](00.check_upstream_inputs.sh) | `compare_pedigree_phase.py check` checks upstream run metadata and software availability. |
| 01 | [01.compare_pedigree_phase.sh](01.compare_pedigree_phase.sh) | [compare_pedigree_phase.py](compare_pedigree_phase.py) matches markers, refines common blocks and runs both WhatsHap comparisons. |
| 02 | [02.summarize_pedigree_comparison.sh](02.summarize_pedigree_comparison.sh) | [summarize_pedigree_comparison.py](summarize_pedigree_comparison.py) sums chromosome counts, records coverage and generates paired statistics and plots. |
| 03 | [03.plot_switch_flip_rates.sh](03.plot_switch_flip_rates.sh) | [plots/plot_switch_flip_rates.py](plots/plot_switch_flip_rates.py) plots non-flip switch rates and flips per covered marker. |

Stage 01 writes matched BCFs, common-block metadata, WhatsHap outputs and count/class tables under `strict/chrN/SAMPLE/SCOPE/`. Stage 02 writes per-individual tables, coverage, descriptive statistics, paired tests and plots; complete reports are linked as `latest_autosomes_report/`.

The default output root is `results_pedigree_comparison/`. Each completed chromosome/proband unit contains `PEDIGREE_COMPARISON.complete`. Figure filenames start with `pedigree_comparison_`; stage 03 uses `pedigree_comparison_nonflip_SER_FER.*`. `PEDIGREE_COMPARISON_PLOTS_DIR` optionally overrides the plotting-script directory.

Existing count tables retain the same columns and can be summarized after their workflow completion markers are renamed to `PEDIGREE_COMPARISON.complete`.

Stage 02 retains total `SER=S/P` and `FER_per_variant=F/N` for its six core paired tests. Stage 03 recalculates `nonflip_SER=s/P` and its corresponding tests; its Holm family is three marker sets × two metrics. Use the P values associated with the plotted metric. Bootstrap intervals in stage 02 resample paired individuals 5,000 times with seed 20261029. Both stages retain the original statistical definitions.

Set `MISSING_PS=chromosome` only for ligated chromosome-wide phase. No extra regional mask is imposed. Shared parental information makes this a pedigree-concordance comparison.

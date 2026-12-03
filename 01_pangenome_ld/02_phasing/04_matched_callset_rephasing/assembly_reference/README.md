# Assembly-relative phase comparison

Compare statistically rephased assembly genotypes with native assembly phase in 160 individuals, excluding every actual scaffold allele.

## Inputs and configuration

Set `REFERENCE`, `ESTIMATE`, `SCAFFOLD` and `PANEL` in [config.sh](config.sh), or set `APGP1_DATA_ROOT`/`ASSEMBLY_ROOT`. The [160-individual list](inputs/160.sample.child-01.list) is included. Inputs are indexed CHM13v2.0 BCFs with compatible allele representation. Software: BCFtools, WhatsHap v2.8 and [requirements.txt](requirements.txt).

## Run

From this directory:

```bash
bash run_chromosome.sh chr22 inputs/160.sample.child-01.list /path/to/results/assembly
# Repeat for chr1–22, then:
bash 03.summarize_and_plot.sh /path/to/results/assembly inputs/160.sample.child-01.list
python3 04.plot_switch_flip_rates.py --summary-dir /path/to/results/assembly/autosome \
  --scope ALL_NON_SCAFFOLD OUT_OF_PANEL IN_PANEL_NON_SCAFFOLD \
  --metrics nonflip_SER FER_per_variant -o /path/to/plots/assembly
```

`run_autosomes.sh SAMPLE_LIST OUTPUT_ROOT` runs the same stages serially across chr1–22 and then summarizes them. For separate chromosome jobs, call `run_chromosome.sh` once per chromosome and summarize after all jobs finish.

## Stages and outputs

| Script | Analysis |
| --- | --- |
| [00.prepare_chromosome_inputs.sh](00.prepare_chromosome_inputs.sh) | Exclude repeated positions before genotype filtering; create exact scaffold/panel catalogues. |
| [01.compare_assembly_phase.sh](01.compare_assembly_phase.sh) | Match phased heterozygotes and run WhatsHap for each non-scaffold marker set. |
| [02.classify_isolated_flips.py](02.classify_isolated_flips.py) | Assign mixed-chain isolated flips to variant classes and aggregate individuals. |
| [03.summarize_and_plot.sh](03.summarize_and_plot.sh) | Merge chromosome summaries and plot. |
| [04.plot_switch_flip_rates.py](04.plot_switch_flip_rates.py) | Plot existing summaries; options select marker sets, metrics and variant classes. |

Outputs include `prepared/chrN/` membership catalogues, per-sample WhatsHap results under `assembly/chrN/`, and per-individual counts/rates under `autosome/`. Coverage and class tables distinguish zero counts from missing evaluations. Isolated-flip assignment requires full longest-block coverage.

`nonflip_SER=s/P` differs from total `SER=S/P`; `FER_per_variant=F/N`. See [classification helpers](classification/README.md) for marker classes and phase blocks.

The [pedigree-relative comparison](../pedigree_reference/README.md) uses `prepared/chrN/` and `assembly/chrN/SAMPLE/ALL_NON_SCAFFOLD/` from this workflow together with the strict pedigree outputs. Keep those upstream files for the pedigree-relative comparison.

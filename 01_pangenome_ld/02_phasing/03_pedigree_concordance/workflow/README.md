# Pedigree comparison stages

Set input paths in [config.sh](config.sh). Run `run_chromosome.sh chr22 OUTPUT_ROOT SAMPLE_LIST` for strict evaluation, out-of-panel selection and isolated-flip classification on one chromosome.

| Order | Script | Purpose |
| --- | --- | --- |
| 1 | [01.compare_pedigree_phase.sh](01.compare_pedigree_phase.sh) | Build original-genotype eligibility, match phased heterozygotes and run WhatsHap for `ALL` and `IN_PANEL`. |
| 2 | [02.compare_out_of_panel_phase.sh](02.compare_out_of_panel_phase.sh) | Remove exact panel-catalogue alleles from matched `ALL` inputs and rerun WhatsHap. |
| 3 | [03.classify_isolated_flips.py](03.classify_isolated_flips.py) | Classify mixed-chain isolated flip centres; `merge` sums chromosome counts within individuals. |
| All stages | [run_chromosome.sh](run_chromosome.sh) | Run stages 1–3 for one chromosome and a proband list. |

After chr1–22 finish, merge with:

```bash
python3 03.classify_isolated_flips.py merge \
  --root /path/to/results/pedigree/flip_calls \
  --samples inputs/136.probands.list --mode strict \
  --tracks ALL IN_PANEL OUT_OF_PANEL -o /path/to/results/pedigree/summary
```

[normalize_allele_case.awk](normalize_allele_case.awk) normalizes sequence-letter case while preserving symbolic and breakend identifiers. [summarize_pairwise.awk](summarize_pairwise.awk) sums WhatsHap counts and recalculates rates. [classification](classification/README.md) contains the required variant and phase-block helpers.

Per-sample outputs are organized as `OUTPUT_ROOT/strict/chrN/SAMPLE/TRACK/`. Zero denominators remain `NA`; incomplete units appear in summary coverage tables. Isolated-flip class assignment requires full common-block coverage.

The downstream [GZ3 workflow](../../04_matched_callset_rephasing/pedigree_reference/README.md) reads `input/reference.bcf` and `input/raw.eligible.bcf`, duplicate-position lists and run metadata from these outputs. Keep the pre-intersection `input/` files.

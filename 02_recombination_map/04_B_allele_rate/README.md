# Recombination profiles around PRDM9 motifs

Compare population-average recombination profiles around predicted Human1-6 (PRDM9 A-type) and Human7 (B-preferred) motifs.

## Inputs and Analysis

1) Use CHM13v2.0 motif coordinates and assembly/SR maps, restricted to autosomal SR-accessible regions.
2) FIMO v5.5.7 scans the canonical CCNCCNTNNCCNC motif and Human1–Human7 motifs at `--thresh 1e-4`. Human1–Human6 are aggregated as A-type motifs; Human7 is B-preferred.
3) Define each motif center by its interval midpoint. Sample rates across ±8 kb in 50-bp steps, normalize by the population-specific genome-wide mean and report mean ±1.96 s.e.m. across motif instances.

## Outputs

Motif-centered mean profiles and 95% intervals.

## Available files

| Entry | Role |
| --- | --- |
| [01_recombination_decay_from_prdm.ipynb](01_recombination_decay_from_prdm.ipynb) | profile construction and visualization |

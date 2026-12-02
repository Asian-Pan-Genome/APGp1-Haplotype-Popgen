# Structural-haplotype differentiation and validation

This directory contains scripts and workflows for summarizing EAS–AFR structural-haplotype and within-SCR SV differentiation.

## Analysis

Define within-SCR SV sites between conserved anchors and estimate Hudson Fst from within- and between-population haplotype differences.

## Outputs

Per-SCR/per-site Fst, population frequencies, structural-haplotype diagrams and validation summaries.
Please note: Top-5% population differentiation is a ranking criterion, not a positive-selection test.

## Available files

| Entry | Role |
| --- | --- |
| [FST.sh](FST.sh) | Fst calculation |
| [par_cal.py](par_cal.py) | Population comparison calculations |
| [sv_ana.py](sv_ana.py) | Bundle/SV haplotype analysis |
| [pie.sh](pie.sh) | Haplotype-distribution preparation |
| [pie.R](pie.R) | Frequency visualization |
| [struc.R](struc.R) | Structural-haplotype visualization |

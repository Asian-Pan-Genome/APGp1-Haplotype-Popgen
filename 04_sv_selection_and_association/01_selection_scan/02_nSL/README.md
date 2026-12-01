# nSL diagnostic scan

nSL was evaluated during development of the SV-centered selection scan. Its neutral discovery counts did not support retaining nSL-only candidates, so it is excluded from the final four-statistic set of 378 SVs.

The supplied scripts prepare CHA inputs, calculate nSL with selscan and normalize scores across autosomes. Inputs are phased variants and the appropriate sample set; outputs are raw/normalized scores and window diagnostics.

Retain these results for method checking and historical comparisons. Final candidate support uses PBS, XP-EHH, XP-nSL and iHH12, as described in [demographic calibration](../../03_demographic_calibration/README.md).

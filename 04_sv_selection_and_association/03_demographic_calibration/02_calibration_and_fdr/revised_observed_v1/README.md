# Supplementary observed-data rescreen

This analysis checks candidate nomination using the complete eligible SV and window backgrounds. It rebuilds site/region ranks, removes each focal SV from its haplotype window, and applies the frozen demographic calibration.

A statistic must pass both observed top-5% criteria and both demographic P <0.05 criteria. PBS, XP-EHH, XP-nSL, nSL and iHH12 are processed; historical candidate lists provide annotations rather than restrict discovery. These five-statistic results support comparison with the paper's four-statistic set.

Supply the runtime configuration and observed/null pairs listed in [input requirements](../INPUTS.md). Python needs numpy, pandas and PyYAML. Configure `REVISED_CONDA_ACTIVATE`, or use an active environment with `REVISED_NO_CONDA=1`. Run the parent `run/` preflight before its per-statistic and merge wrappers.

Outputs include per-statistic SV tables, candidate lists, counts and frozen selection rules. This step consumes existing null scores; it does not generate neutral simulations or estimate FDR.

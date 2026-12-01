# Supplementary observed-data rescreen

This analysis checks selection candidates against the complete observed SV background. Site and regional ranks are rebuilt before applying demographic P-value filters, allowing differences from the historical candidate lists to be inspected.

Each statistic must pass both observed top-5% criteria and both demographic P < 0.05 criteria. The supplied implementation processes PBS, XP-EHH, XP-nSL, nSL and iHH12; its five-statistic outputs are supplementary to the paper's final four-statistic set.

Supply the existing runtime configuration and score/pair tables listed in `../INPUTS.md`. Set `REVISED_CONDA_ACTIVATE` to the local activation script, or use an already active Python environment with `REVISED_NO_CONDA=1`. Python requires numpy, pandas and PyYAML. Run preflight before the per-statistic wrappers and merge.

Outputs contain per-statistic SV results, combined candidate tables, counts and frozen rules. This step neither generates new neutral simulations nor estimates FDR.

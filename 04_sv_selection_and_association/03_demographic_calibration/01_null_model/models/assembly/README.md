# Frozen assembly demographic model

This model describes the demographic history of CHA, OTH and AFR in the assembly-derived panel. PBS and haplotype-based simulations share it to generate neutral expectations for the selection analysis.

| File | Use |
| --- | --- |
| `best_fit.yaml` | Demes model used as input to neutral simulations. |
| `best_fit.tsv` | Fitted parameters, likelihood and fitting seed. |
| `all_restarts.tsv` | Recorded fitting run and likelihood. |

Use the supplied model when reproducing the paper. The PBS module retains the model-fitting code for provenance. Times are in generations; the fitted parameter values are preserved as supplied.

The single fitting run recorded here is separate from the ten neutral simulation replicates. The PanGenie CHB/CEU/YRI analysis uses its own demographic model.

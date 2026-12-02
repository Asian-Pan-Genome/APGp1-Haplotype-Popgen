# Reconstruct archived C069 comparison inputs

This study-specific utility connects the corrected C069 pedigree outputs to the fixed-callset comparison. It reads the archived pre-intersection reference (`input/reference.bcf.old`), original duplicate-position lists and the corrected `ALL/reference.bcf`.

Small-variant phase is retained from the archive. Corrected SV phase is used only for exact alleles represented in the corrected comparison; SVs outside that correction scope are excluded and listed. The utility does not exchange parental calls.

From the parent pedigree-relative directory:

```bash
bash archived_input_repair/01.prepare_C069.sh "$PWD" chr22
```

Configure `PEDIGREE_RESULTS` and `PEDIGREE_PACKAGE` in the parent `config.sh`. Outputs restore the pre-intersection reference and duplicate lists and include reconstruction counts. This route is for the archived study outputs; fresh runs use the ordinary upstream genotype inputs. Run `restore_C069_gz3_inputs.py --help` for explicit paths and [tests](tests/README.md) for the synthetic reconstruction check.

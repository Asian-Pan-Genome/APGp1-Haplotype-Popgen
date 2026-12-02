# Archived-input reconstruction check

From the phasing root:

```bash
python3 04_matched_callset_rephasing/pedigree_reference/archived_input_repair/tests/test_bridge.py \
  --workdir /path/to/new_test_directory \
  --workflow-dir "$PWD/03_pedigree_concordance/workflow" \
  --gz3-dir "$PWD/04_matched_callset_rephasing/pedigree_reference"
```

The test checks retained small-variant phase, corrected SV overlap, exclusion of SVs outside the correction scope and the downstream WhatsHap counts. Inputs are synthetic.

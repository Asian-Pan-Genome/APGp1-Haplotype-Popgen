# Synthetic workflow check

Run from the parent analysis directory with BCFtools, WhatsHap v2.8 and the Python dependencies installed:

```bash
python3 tests/test_workflow_integration.py --workdir /path/to/new_test_directory
```

The test creates one synthetic trio, runs the comparison and verifies mixed-chain SV flip centres in `ALL`, `IN_PANEL` and `OUT_OF_PANEL`, including plot generation. It uses no study genotypes.

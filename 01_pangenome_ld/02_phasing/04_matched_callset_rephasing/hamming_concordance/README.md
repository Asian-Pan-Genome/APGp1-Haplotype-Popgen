# Blockwise Hamming concordance

Measure phase agreement between native and statistically rephased assembly genotypes at non-scaffold alleles. One orientation is chosen per phase block; these counts differ from isolated-flip events.

## Run

Set the native, rephased, actual scaffold and complete panel paths, then run from this directory:

```bash
REFERENCE_VCF=/path/to/native.bcf ESTIMATE_VCF=/path/to/rephased.bcf \
  SCAFFOLD_VCF=/path/to/actual_scaffold.bcf PANEL_SITES_VCF=/path/to/panel.bcf \
  MISSING_PS=chromosome \
  bash run_chr.sh chr22 ../assembly_reference/inputs/160.sample.child-01.list /path/to/hamming
```

Repeat chr1–22 and aggregate with `bash merge_autosome_concordance_v3_2.sh /path/to/hamming`. `ALIGNMENT=whatshap` selects minimum-Hamming block orientation; `ALIGNMENT=scaffold` uses usable scaffold anchors. Chromosome-wide missing-PS handling applies only to ligated phases.

## Scripts and outputs

`classify_scaffold_phase.py` reads VCF/BCF inputs; `classify_whatshap_tsv.py` processes existing longest-block tables. `run_existing_whatshap.sh` wraps the latter route. `summarize_concordance.py` and `summarize_whatshap_classes.py` aggregate counts without pooling different orientations or coverage scopes.

Outputs include per-individual/variant-class concordance counts, exclusion summaries and optional per-site tables. Duplicate conflicts are excluded per sample and exact allele; other ALT alleles at the same position may remain. This differs from the union-of-duplicate-positions policy in the switch/flip workflows, so denominators differ.

Software: Python 3 and [requirements.txt](requirements.txt). Run the existing synthetic tests with `python3 -m unittest discover -s . -p 'test*.py'`; command-line utilities document options through `--help`.

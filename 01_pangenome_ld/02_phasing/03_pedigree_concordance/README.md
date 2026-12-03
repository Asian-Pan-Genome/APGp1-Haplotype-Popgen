# Concordance with pedigree-informed phase

Compare native assembly phase and three short-read statistical phasing strategies with the same pedigree-informed reference in 136 APGp1 probands. SNPs, indels and SVs are evaluated on a mixed-marker chain.

## Inputs

Original trio genotypes, pedigree-phased genotypes, assembly phase, and short-read phase without a panel (`plain`), with a reference panel (`panel_only`) or with a panel-derived scaffold (`panel_scaffold`). The complete panel catalogue defines out-of-panel alleles.

Set paths in [workflow/config.sh](workflow/config.sh), or export `APGP1_DATA_ROOT` and individual path overrides. The [136-proband](workflow/inputs/136.probands.list) and [160-individual](workflow/inputs/160.sample.child-01.list) lists are included. Supply `workflow/inputs/136_trio-01.sample.fam` with three columns: child, father, mother. The `.fam` suffix does not indicate six-column PLINK format.

Software: BCFtools, WhatsHap v2.8 and the Python packages in [requirements.txt](requirements.txt). [Upstream phase construction](upstream/README.md) additionally uses SHAPEIT5 v5.1.1.

## Run

From this directory, after configuring paths:

```bash
bash workflow/run_chromosome.sh chr22 /path/to/results/pedigree workflow/inputs/136.probands.list
# Repeat for chr1–22, then merge chromosome counts:
python3 workflow/03.classify_isolated_flips.py merge \
  --root /path/to/results/pedigree/flip_calls \
  --samples workflow/inputs/136.probands.list --mode strict \
  --tracks ALL IN_PANEL OUT_OF_PANEL -o /path/to/results/pedigree/summary
```

`strict` uses original complete heterozygous child calls with Mendelian-compatible parents and at least one homozygous parent. The separate `joint` mode also admits transmission-ambiguous sites resolved by statistical phasing.

| Marker set | Definition |
| --- | --- |
| `ALL` | Exact alleles shared by the reference, assembly, plain and panel-scaffold estimates. |
| `IN_PANEL` | Shared markers additionally represented in the panel-only phased output. |
| `OUT_OF_PANEL` | `ALL` markers absent from the complete panel allele catalogue. |

`IN_PANEL` and `OUT_OF_PANEL` are not guaranteed to partition `ALL`, because panel-only output and catalogue membership are different criteria. Each comparison within a marker set uses identical alleles and heterozygous genotypes across methods.

## Outputs

Per-individual switch/flip counts and rates, variant-class isolated-flip counts, marker denominators and chromosome coverage tables. Duplicate positions are excluded before genotype filtering. Counts are summed within individuals across chromosomes; definitions are in the [parent metric table](../README.md#metrics).

See [workflow](workflow/README.md) for individual stages and [plots](plots/README.md) for visualization. The pre-intersection pedigree outputs also supply the [pedigree-relative comparison](../04_matched_callset_rephasing/pedigree_reference/README.md). The comparison measures pedigree concordance because parental information also contributes to native assembly phase.

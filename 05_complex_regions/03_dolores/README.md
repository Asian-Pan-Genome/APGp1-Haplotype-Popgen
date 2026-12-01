# DoLoReS scan for long-persisting clades

Relate ARGs built from the long-read (LR) and short-read (SR) SNP calls of 97 CHA individuals (194 haplotypes), scanned with DoLoReS (Ignatieva et al. 2025, *Mol. Biol. Evol.* 42:msaf190) for clades that persist along the genome for longer than their branch length and the local recombination rate allow. Significant regions are then intersected with SCRs and common inversions.

## Scripts (in run order)

SLURM scripts; paths are placeholders (`/path/to/...`) to set for your cluster.

- `filter_bisnp.sh` — keep strictly biallelic, minimally represented SNPs from the LR and SR VCFs, with verification of the output.
- `make_relate_map.sh` — convert the published CHM13-native 1kGP CHB recombination map (pyrho) to Relate's map format, padded to the full chromosome.
- `run_prep.sh` — drop sites with missing genotypes, convert VCF to haps/sample, build poplabels and polarize against the ancestral genome.
- `run_relate.sh` — per-chromosome Relate inference, tree-sequence conversion, population-size estimation and branch-length re-estimation.
- `run_popsize_gw.sh` — estimate one genome-wide demography per dataset jointly across all autosomes.
- `overnight_dolores.sh` — run DoLoReS per chromosome and dataset, on trees with branch lengths re-estimated under the genome-wide demography or on raw Relate output.
- `inv_overlap.py` — test whether DoLoReS significant clades and merged regions are enriched in common inversions (clade-level Fisher test, region-level permutation test).
- `run_inv_overlap.sh` — SLURM wrapper running `inv_overlap.py` over the 1 kb, 5 kb and 10 kb inversion sets.

## Notebook

- `dolores_significant_hits.ipynb` — clade filtering, significant clades and regions (Table 1), genome-wide p-values (Fig. 1) and the HLA class II hit (Fig. 2).

<!-- directory-scaffold:start -->
## Directory navigation

- [Parent directory](../README.md)
- [Directory and task index](../../docs/DIRECTORY_STRUCTURE.md)

<!-- directory-scaffold:end -->

# Construct pedigree and short-read phases

These scripts prepare the phased inputs consumed by [pedigree concordance](../README.md). Existing completed BCFs can be supplied directly to `workflow/config.sh`.

| Script | Input and output |
| --- | --- |
| [01.prepare_trio_genotypes.sh](01.prepare_trio_genotypes.sh) | Subset original small variants and PanGenie SVs to 408 trio members, concatenate and update AC/AN. |
| [02.phase_trio_genotypes.sh](02.phase_trio_genotypes.sh) | Phase the merged trio callset using SHAPEIT5 and the pedigree. |
| [03.phase_short_read_genotypes.sh](03.phase_short_read_genotypes.sh) | Prepare 160 probands and run plain, reference-panel and panel-scaffold phasing. |

Run from the parent analysis directory:

```bash
awk '{for(i=1;i<=3;i++) print $i}' workflow/inputs/136_trio-01.sample.fam \
  | sort -u > /path/to/408.samples.list
SMALL_VCF=/path/to/trio.small.vcf.gz SV_VCF=/path/to/pangenie.sv.vcf.gz \
  SAMPLE_LIST=/path/to/408.samples.list OUT_ROOT=/path/to/trio_nl \
  bash upstream/01.prepare_trio_genotypes.sh chr22
BASE_DIR=/path/to/trio_nl PEDIGREE="$PWD/workflow/inputs/136_trio-01.sample.fam" \
  MAP=/path/to/maps/chr22.t2t.scaled.gmap.gz \
  bash upstream/02.phase_trio_genotypes.sh chr22 8
SMALL_VCF=/path/to/proband.small.vcf.gz SV_VCF=/path/to/pangenie.sv.vcf.gz \
  OUT_ROOT=/path/to/sr_160 PANEL_CATALOGUE=/path/to/1KGP.CHM13.bcf \
  MAP=/path/to/maps/chr22.t2t.scaled.gmap.gz \
  bash upstream/03.phase_short_read_genotypes.sh chr22 all workflow/inputs/160.sample.child-01.list
```

The trio merge retains the study-specific small-variant sample rename `C108-CZA-03` to `C108-CZA08-03`. Trio phasing retains the supplied MCMC/PBWT settings, `--filter-maf 0.001`, `--hmm-ne 135000` and `--pedigree`. The 160-proband wrapper also accepts `prepare`, `plain`, `ref` and `scaffold` as individual stages.

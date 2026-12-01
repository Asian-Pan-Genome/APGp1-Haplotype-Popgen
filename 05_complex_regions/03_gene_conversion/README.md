# Structural-haplotype gene conversion

This workflow identifies putative interlocus gene-conversion tracts in
structural complex regions (SCRs) using haplotype-resolved assemblies. It is
adapted from the window-remapping strategy of Vollger et al. (2023), with one
reference assembly selected for each structural-haplotype group.

All genomic coordinates in input and output tables are **0-based, half-open**.

## Requirements

- Python 3.9 or later
- [minimap2](https://github.com/lh3/minimap2)
- [rustybam](https://github.com/vollgerlab/rustybam), or an executable named `rb`

Optional plotting requires R with the Bioconductor packages `karyoploteR`,
`GenomicRanges`, and `IRanges`.

## Input files

### Structural-haplotype assignments

`haplotypes.tsv` contains one sample assignment per row:

```text
haplotype	sample
H1	HG002_hap1
H1	HG005_hap2
H2	HG00733_hap1
```

An optional `is_reference` column can select the reference explicitly:

```text
haplotype	sample	is_reference
H1	HG002_hap1	1
H1	HG005_hap2	0
H2	HG00733_hap1	1
```

Without an explicit reference, the workflow selects a representative using
sequence ambiguity and length criteria. The decision is recorded in
`reference_manifest.tsv`.

### Assembly manifest

When the target region has already been extracted into a separate FASTA, use
the minimal three-column table:

```text
sample	genome_fasta	region_id
HG002_hap1	/genomes/HG002.hap1.fa	HG002_hap1_region
HG005_hap2	/genomes/HG005.hap2.fa	HG005_hap2_region
```

`region_id` must match a FASTA record in `region-fasta`. Relative genome paths
are resolved relative to `assemblies.tsv`. If coordinates are omitted, each
region is mapped back to its own whole-genome FASTA and the inferred locus is
written to `sample_coordinates.tsv`.

Explicit coordinates can be supplied when a region has multiple equally good
whole-genome placements:

```text
sample	genome_fasta	contig	start	end	strand	region_id
HG002_hap1	/genomes/HG002.hap1.fa	chr16	28300000	28700000	+	HG002_hap1_region
```

The FASTA sequence must have length `end - start`. For `strand=-`, the FASTA
record should be the reverse complement of the genomic interval.

### Region FASTA

`region-fasta` is an uncompressed multi-FASTA containing one pre-cut region per
sample:

```text
>HG002_hap1_region
ACGT...
>HG005_hap2_region
ACGT...
```

## Quick start

Run from this directory:

```bash
bash run_gene_conversion_pipeline.sh \
  --haplotypes haplotypes.tsv \
  --assemblies assemblies.tsv \
  --region-fasta all_regions.fa \
  --output-dir gene_conversion \
  --threads 16
```

Use `--dry-run` to validate the inputs, select references, and write the
initial commands without running alignments. The main defaults follow the
published strategy: 10-kbp structural-variant breakpoints, 1-kbp windows, and
100-bp steps.

## Workflow

For each structural haplotype, the pipeline:

1. selects one reference assembly and maps pre-cut regions back to their
   whole-genome assemblies when coordinates are not provided;
2. aligns each non-reference region to the structural-haplotype reference;
3. trims redundant alignments and breaks them at structural variants larger
   than 10 kbp, retaining alignments covering at least 10% of the reference
   region;
4. remaps overlapping windows to the reference whole genome and identifies
   windows whose best location is discordant with the syntenic acceptor locus;
5. merges adjacent candidate windows and realigns each merged tract; and
6. compares the tract with the putative donor and acceptor sequences, computes
   the one-sided binomial *P* value, and applies the alignment filters used for
   high-confidence calls.

The selected reference is skipped by default because self-comparison cannot
provide an independent conversion call. Use `--include-reference` to analyze
it explicitly.

## Outputs

The pipeline writes the following files under `--output-dir`:

- `reference_manifest.tsv`: selected reference and reference coordinates per
  structural haplotype;
- `sample_coordinates.tsv`: supplied or inferred whole-genome coordinates for
  every region;
- `sample_qc.tsv`: per-sample status and counts for each analysis stage;
- `candidate_windows.tsv`: all remapped windows and candidate flags;
- `candidate_events.tsv`: merged tracts, donor/acceptor coordinates,
  alignments, mismatch statistics, *P* values, and FDR values;
- `candidate_events.bed`: acceptor BED fields with donor and sample metadata;
- `high_confidence_events.tsv`: events passing the alignment filters and
  unadjusted *P* < 0.05;
- `run_summary.json`: parameters, counts, and cleanup statistics; and
- `cleanup.log.tsv`: removed intermediate filenames and byte counts, when
  cleanup occurred.

The retained per-sample files needed by the variant postprocessor are:

```text
haplotypes/<haplotype>/
├── reference_region.fa
└── samples/<sample>/
    ├── query_region.fa
    ├── syntenic.filtered.paf
    └── candidate_events.best.paf
```

## Variant analysis

After a completed run, classify sequence changes within high-confidence events:

```bash
python3 describe_event_variants.py \
  --pipeline-dir gene_conversion
```

The output directory `gene_conversion/event_variants/` contains event-level
variant tables, donor-supported subsets, and summary tables. This postprocessor
uses only the Python standard library and does not rerun minimap2.

## Plot donor–acceptor links

With R and the Bioconductor dependencies installed:

```bash
Rscript plot_gene_conversion_links.R \
  --events gene_conversion/high_confidence_events.tsv \
  --regions-bed regions.bed \
  --output-dir gene_conversion/karyotype_links
```

The default `--link-style both` produces two separate views for each plot
group: a midpoint-link plot and a full donor/acceptor interval-ribbon plot.
Donor intervals are merged for color assignment within each reference and
chromosome; individual events are not collapsed. Use `--color-by sample` or
`--color-by haplotype` for alternative color schemes. A BED file can be used
without a `.fai` file. See the script help for layout, transparency, strand,
and output-format options.

## Intermediate-file cleanup

Disposable FASTA/PAF files and generated `.mmi` indexes are removed as soon as
their stage is complete. Final result tables and the files required for variant
analysis are retained. Use `--keep-intermediates` to preserve all intermediates
for debugging or a full audit trail. Files removed by cleanup are recorded in
`cleanup.log.tsv`; a failed run leaves files from unfinished stages available
for diagnosis.

## Method reference

Vollger et al., [Increased mutation and gene conversion within human segmental duplications](https://doi.org/10.1038/s41586-023-05895-y), *Nature* (2023).

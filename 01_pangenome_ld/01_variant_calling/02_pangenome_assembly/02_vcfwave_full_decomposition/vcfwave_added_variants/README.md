# Variants added by full vcfwave decomposition

This workflow compares primary and fully decomposed pangenome callsets to identify added SNP, indel and structural variant records and characterize their genomic context.

## Workflow

1. **Identify added records.** Compare the two callsets to distinguish shared records from those present only in the fully decomposed callset.
2. **Summarize genomic context and frequency.** Compare added and shared records across GIAB genomic stratifications and minor allele frequency groups.
3. **Link added records to source alleles.** Trace added records to their original multiallelic loci (source bubbles) and examine how their number relates to source allele lengths.

## Inputs and requirements

- Prepared primary and fully decomposed VCFs, together with the original multiallelic source VCF, in T2T-CHM13v2.0 coordinates.
- CHM13 stratifications from [GIAB genome stratifications v3.6](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/).
- Bash, bcftools and Python with NumPy, pandas, Matplotlib and SciPy.

## Run

Set your input and output paths in the configuration:

```bash
cp config.example.sh config.sh
# Edit config.sh for your files.
bash cmd all config.sh
```

## Outputs

Autosomal summary tables describe genomic context, allele frequency and added-record counts per source bubble. Plots show the relationship between these counts and source allele lengths.


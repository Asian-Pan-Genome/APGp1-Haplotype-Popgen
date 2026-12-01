# APGp1-Haplotype-Popgen
Code and methods for population-genetic analyses of assembly-resolved haplotypes, recombination, natural selection and short-read genotyping, with an emphasis on East Asian populations and structurally complex human loci.

---

## Overview

Main contents:

* [01](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/01_pangenome_ld) - variants and phasing comparison
* [02](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/02_recombination_map) - recombination landscape and PRDM9 genotyping
* [03](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/03_arg_selection) - ARG reconstruction and ARG-based selection scan
* [04](./04_sv_selection_and_association/) - SV selection scans, calibration and functional associations
* [05](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/05_complex_regions) - LD, recombination feature, and selection in genomic complex regions
* [06](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/06_genotyping_panel) - pangenome-based genotyping for short-read data

See each subfolder's `README.md` for details.

---

## Data Access

All **source data** and available download/request links are shown in the corresponding subfolders.
Navigation:

- Genomes & Variant callsets:
  + [GRCh38](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/)
  + [CHM13v2.0](https://s3-us-west-2.amazonaws.com/human-pangenomics/T2T/CHM13/assemblies/analysis_set/chm13v2.0.fa.gz)
  + [CN1v1.0](https://genome.zju.edu.cn/Downloads)
  + [HG002](https://github.com/marbl/HG002)
  + [APGp1 assemblies](https://ngdc.cncb.ac.cn/bioproject/browse/PRJCA030428) (NOTE: Access to the APGp1 assemblies is publicly available, whereas access to the raw data is restricted to protect participant confidentiality. For details, see the [APGp1 repository](https://github.com/Asian-Pan-Genome/).)
  + [HPRCy1 assemblies](https://data.humanpangenome.org/assemblies)
  + [HGSVC3 assemblies](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/)
  + [APGp1 + HPRCy1 + HGSVC3 pangenome graph](https://genome.zju.edu.cn/APG/Resources#graphs)
  + [Great apes T2T assemblies](https://github.com/marbl/Primates)
  + [CHM13 based 1kGP 3202 reference panel](https://s3-us-west-2.amazonaws.com/human-pangenomics/index.html?prefix=T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/Phased_SHAPEIT5_v1.1/)
  + [GRCh38 based 1kGP 3202 reference panel](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/)
  + [GnomAD SVs](https://registry.opendata.aws/broad-gnomad) (v4.1.0)

- Recombination map:
  + [1KGP T2T-CHM13v2.0 recombination maps](https://zenodo.org/records/14891074)

- Publicly available functional summary statistics:
  + [QTL sites of GTEx v10](https://www.gtexportal.org/home/downloads/adult-gtex/qtl)
  + [GWAS catalog](https://www.ebi.ac.uk/gwas/docs/file-downloads)
  + [Regulatory elements annotation](https://downloads.wenglab.org/GRCh38-cCREs.Lifted-hs1.bed)
  + [The 1000 Chinese Pangenome (1KCP) peripheral blood eQTLs](https://yanglab.westlake.edu.cn/1kcp/eqtls) or [download all summary here](https://yanglab.westlake.edu.cn/1kcp/download)

- NGS BAM files for genotyping: [1,273 selected 1kGP & HGDP sample list](https://github.com/Asian-Pan-Genome/APGp1-Haplotype-Popgen/tree/main/06_genotyping_panel)



## Study resources and provenance

The study combines 320 APGp1 haplotypes from 160 East Asian participants with 216 HPRCy1/HGSVC3 haplotypes (536 sampled haplotypes, 268 diploid individuals). Reference genomes and graph-panel sizes are specified by each workflow.

| Resource generation | Source |
| --- | --- |
| Cohort and assembly metadata | [APGp1 resource repository](https://github.com/Asian-Pan-Genome/APGp1) and [metadata](https://github.com/Asian-Pan-Genome/APGp1/blob/main/APGp1_metadata.csv) |
| Assembly and QC | [Genome_assembly](https://github.com/Asian-Pan-Genome/APGp1/tree/main/Genome_assembly), [QC](https://github.com/Asian-Pan-Genome/APGp1/tree/main/QC) |
| Graph and inversion resources | [Pangenome_graph](https://github.com/Asian-Pan-Genome/APGp1/tree/main/Pangenome_graph), [Inversions](https://github.com/Asian-Pan-Genome/APGp1/tree/main/Inversions) |
| Complexity-window annotations | [Companion decomposition framework](https://github.com/Hanjunmin/complex_region/tree/main/01_complexregion_decomposition) |
| Study-specific analyses | The six directories in this repository; revised Supplementary Tables 1–33 |

Source sequencing/assembly generation is documented in the companion resource study. This repository processes those resources for population-genetic analyses. Window-level complexity labels are inputs to final SCR construction and are distinct from the final SCR intervals. The 1KCP analysis reuses published eQTL summaries.

## Cohorts and masks

| Analysis | Study subset / definition |
| --- | --- |
| Relatedness-filtered population analyses | 258 unrelated individuals; KING v2.3.2; 13 related pairs identified and ten individuals excluded |
| Phasing concordance | 136 probands with pedigree reference; a separate fixed-callset comparison uses 160 individuals |
| CHA recombination/discovery | 99 unrelated CHA individuals; discovery comparators OTH = 40 and AFR = 49 |
| DoLoReS comparison | 97 unrelated CHA individuals; retain the method-specific sample list |
| Independent SV replication | 103 CHB, 99 CEU and 108 YRI individuals |
| PanGenie global evaluation | 449 1kGP plus 824 HGDP individuals |
| Controlled panel comparisons | 20 held-out genomes; three replicate panel series shared by both genotypers |

Autosomal analyses use CHM13v2.0 coordinates unless a resource-specific liftover is stated. Centromeres/telomeres are masked. General accessibility uses Panmask pm151a-v2; selection uses the more stringent pm151b-v3 mask. GIAB CHM13v2.0 v3.6 stratifications are used where specified. VCF positions are 1-based; BED intervals are 0-based and half-open.

The APGp1 resource includes 142 trio-informed and 18 Hi-C-informed assemblies. Parental information contributes to both native trio assemblies and the pedigree benchmark, so their comparison measures concordance. The revised manuscript documents institutional ethics approvals, participant/parental consent, guardian consent and assent where applicable, and human-genetic-resource registrations 2026BAT00614 and 2026BAT00479. Access to raw APGp1 sequencing follows the APG DAC/NGDC process above.

## Code availability and interpretation

The READMEs describe the revised manuscript, response and supplementary information dated 28 November 2026. Existing scripts and supplied analysis bundles are included where available. Directories without a supplied implementation document the study methods and explicitly state that they are documentation only. A directory entry or reported result is not a claim that an executable, its complete inputs or a full-cohort rerun is included.

| Area | Main entries and scope |
| --- | --- |
| Variants, phasing and LD | [Validation](01_pangenome_ld/01_variant_calling/03_validation/README.md), [phasing](01_pangenome_ld/02_phasing/README.md), [LD](01_pangenome_ld/03_ld_structure/README.md) |
| Recombination | [Map inference](02_recombination_map/01_recombination_map/README.md), [revised landscape methods](02_recombination_map/03_recombination_landscape_analysis/README.md) |
| ARGs | [Inference and scans](03_arg_selection/README.md); SNP genealogies, with SV point-encoding retained as a diagnostic |
| SV candidates | [Four-statistic scan and calibration](04_sv_selection_and_association/README.md); final378 discovery, 248 testable and 132 independently replicated |
| Complex loci | [SCR/haplotype workflows](05_complex_regions/README.md), flanking LD and locus-specific evidence |
| Short-read genotyping | [PanGenie and Locityper](06_genotyping_panel/README.md), [shared controlled design](06_genotyping_panel/00_panel_design/README.md) |

Pyrho inference uses unphased genotypes and estimates population-level LD-based rates. Flanking LD is a proxy for linkage history. Selection scans prioritize linked candidates: the final four-statistic union has a reported plug-in FDR of 0.39 from ten neutral replicates. Expression/phenotype associations and predicted motifs do not establish a causal selected allele.

Study software versions include Minigraph–Cactus 2.7.2, vcfwave 1.0.13, SHAPEIT5 5.1.1, WhatsHap 2.8, PLINK 1.90b7.2, SMC++ 1.15.2, selscan 2.0.0/norm 1.3.0, PGR-TK 0.6.0, PanGenie 4.2.1 and Locityper 1.0.0. Stage-specific versions and supplied-code defaults are documented in individual workflows; an unspecified upstream version is not replaced with “latest”. Large VCF/BAM/FASTA/ARG files remain external inputs.

## Contact

For questions or issues, please contact the corresponding author or open an issue on the GitHub repository.

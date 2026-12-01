# Repository directory and task index

This index follows the approved revision directory plan. Task IDs are stable references for later uploads and documentation updates. Existing workflow files remain in place except for the renamed `04` root.

The former `04_adaptive_sv_candidates/` directory is now `04_sv_selection_and_association/`. The published `05_complex_regions/02_structural_haplotype/flank_ld/` path is retained. DoLoReS implementation files remain in `05_complex_regions/03_dolores/`; the new ARG entry points link to them.

Only analysis directories, required parents and shared support directories are initialized at this stage. Additional `scripts/`, `config/`, `examples/` and `results/` containers will be added when actual files require them. A scaffold is a location for future files and does not indicate a complete executable workflow.

## Analysis and shared-resource entry points

| Task IDs | Directory | Purpose |
| --- | --- | --- |
| T001 | [./](../README.md) | Main README and study transparency documentation. |
| T006 | [01_pangenome_ld/01_variant_calling/02_pangenome_assembly/02_vcfwave_full_decomposition/](../01_pangenome_ld/01_variant_calling/02_pangenome_assembly/02_vcfwave_full_decomposition/README.md) | Full vcfwave decomposition, original graph-bubble provenance and genomic stratification. |
| T007 | [01_pangenome_ld/01_variant_calling/03_validation/01_matched_callsets/](../01_pangenome_ld/01_variant_calling/03_validation/01_matched_callsets/README.md) | Matched-callset heterozygous variant summaries and the short-read Manta comparison. |
| T008 | [01_pangenome_ld/01_variant_calling/03_validation/02_private_snp_hifi/](../01_pangenome_ld/01_variant_calling/03_validation/02_private_snp_hifi/README.md) | Frequency-stratified and HiFi-supported validation of pangenome-private SNPs. |
| T009 | [01_pangenome_ld/02_phasing/03_pedigree_concordance/](../01_pangenome_ld/02_phasing/03_pedigree_concordance/README.md) | Pedigree phase concordance, switch/flip summaries and panel membership comparisons. |
| T010 | [01_pangenome_ld/02_phasing/04_matched_callset_rephasing/](../01_pangenome_ld/02_phasing/04_matched_callset_rephasing/README.md) | Statistical rephasing of fixed assembly genotypes and evaluation outside scaffold sites. |
| T011 | [01_pangenome_ld/02_phasing/05_trio_hic_comparison/](../01_pangenome_ld/02_phasing/05_trio_hic_comparison/README.md) | Response-only comparison of trio-informed and Hi-C-informed assemblies for the same individuals. |
| T012 | [01_pangenome_ld/03_ld_structure/02_haploblock/](../01_pangenome_ld/03_ld_structure/02_haploblock/README.md) | LD-block coverage and sensitivity to repeat and accessibility masks. |
| T013 | [01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/](../01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/README.md) | SV-centric linkage distributions, ECDF plots and functional tagging summaries. |
| T018 | [02_recombination_map/02_prdm9_genotyping/](../02_recombination_map/02_prdm9_genotyping/README.md) | PRDM9 zinc-finger and allele catalogs, including read support for novel modules. |
| T016 | [02_recombination_map/03_recombination_landscape_analysis/inversion_controls/](../02_recombination_map/03_recombination_landscape_analysis/inversion_controls/README.md) | Inversion provenance, validation scope and matched-control/flanking-region recombination analyses. |
| T017 | [02_recombination_map/03_recombination_landscape_analysis/inversion_stratification/](../02_recombination_map/03_recombination_landscape_analysis/inversion_stratification/README.md) | Response-only inversion recurrence and population-structure sensitivity comparisons. |
| T014 | [02_recombination_map/03_recombination_landscape_analysis/map_comparison/](../02_recombination_map/03_recombination_landscape_analysis/map_comparison/README.md) | Comparison of assembly-derived and short-read recombination maps across genomic scales. |
| T015 | [02_recombination_map/03_recombination_landscape_analysis/sd_cluster_aware/](../02_recombination_map/03_recombination_landscape_analysis/sd_cluster_aware/README.md) | Cluster-aware recombination analyses of segmental-duplication copy pairs and genomic controls. |
| T019 | [02_recombination_map/04_B_allele_rate/](../02_recombination_map/04_B_allele_rate/README.md) | Motif-centered recombination profiles for the PRDM9 analyses. |
| T020 | [03_arg_selection/01_arg_construction/](../03_arg_selection/01_arg_construction/README.md) | Matched SNP and sample inputs for ARG reconstruction and method comparisons. |
| T021 | [03_arg_selection/02_positive_selection/](../03_arg_selection/02_positive_selection/README.md) | ARG-based selection statistics, simulation benchmarks and candidate-locus summaries. |
| T022 | [03_arg_selection/03_balancing_selection/](../03_arg_selection/03_balancing_selection/README.md) | HLA ARG posterior summaries and their joint visualization with LD and recombination. |
| T023 | [03_arg_selection/04_sv_signatures_dolores/](../03_arg_selection/04_sv_signatures_dolores/README.md) | DoLoReS clade-persistence results, filtering and inversion-overlap comparisons. |
| T024 | [03_arg_selection/diagnostics/sv_point_encoding/](../03_arg_selection/diagnostics/sv_point_encoding/README.md) | Response-only diagnostic analyses encoding SVs as point variants for SINGER/CLUES2. |
| T002 | [04_sv_selection_and_association/](../04_sv_selection_and_association/README.md) | SV selection scans, demographic calibration, independent replication and functional associations. |
| T025 | [04_sv_selection_and_association/00_sv_allele_polorization/02_preprocessing/](../04_sv_selection_and_association/00_sv_allele_polorization/02_preprocessing/README.md) | Ancestral polarization and preprocessing that preserves the original haplotype phase. |
| T026 | [04_sv_selection_and_association/01_selection_scan/](../04_sv_selection_and_association/01_selection_scan/README.md) | SV selection scans and the corresponding site and regional evidence. |
| T031 | [04_sv_selection_and_association/02_functional_relevance/01_GnomAD/](../04_sv_selection_and_association/02_functional_relevance/01_GnomAD/README.md) | Representation-aware matching of candidate SVs to the gnomAD SV resource. |
| T032 | [04_sv_selection_and_association/02_functional_relevance/02_1KCP/](../04_sv_selection_and_association/02_functional_relevance/02_1KCP/README.md) | Matching to published 1KCP SV/eQTL summaries, enrichment and association plots. |
| T034 | [04_sv_selection_and_association/02_functional_relevance/04_UKB_WAS/](../04_sv_selection_and_association/02_functional_relevance/04_UKB_WAS/README.md) | UK Biobank SV matching, association summaries and multiple-testing correction. |
| T033 | [04_sv_selection_and_association/02_functional_relevance/05_ld_and_gene_enrichment/](../04_sv_selection_and_association/02_functional_relevance/05_ld_and_gene_enrichment/README.md) | LD-based functional tagging and gene-enrichment summaries for the final SV candidates. |
| T035 | [04_sv_selection_and_association/02_functional_relevance/06_selected_haplotypes/](../04_sv_selection_and_association/02_functional_relevance/06_selected_haplotypes/README.md) | Selected-haplotype summaries and locus figures for SLC19A2 and EDARADD-LGALS8. |
| T036 | [04_sv_selection_and_association/02_functional_relevance/07_breakpoint_repeat_validation/](../04_sv_selection_and_association/02_functional_relevance/07_breakpoint_repeat_validation/README.md) | Response-only breakpoint and repeat-annotation checks at the EDARADD locus. |
| T027 | [04_sv_selection_and_association/03_demographic_calibration/01_null_model/](../04_sv_selection_and_association/03_demographic_calibration/01_null_model/README.md) | Demographic model fitting and replicated neutral simulations used for calibration. |
| T028 | [04_sv_selection_and_association/03_demographic_calibration/02_calibration_and_fdr/](../04_sv_selection_and_association/03_demographic_calibration/02_calibration_and_fdr/README.md) | Demographic site/region calibration, joint plug-in FDR and final candidate assembly. |
| T029 | [04_sv_selection_and_association/04_independent_replication/](../04_sv_selection_and_association/04_independent_replication/README.md) | Independent PanGenie-based SV selection replication in external population samples. |
| T030 | [04_sv_selection_and_association/05_candidate_genotypability/](../04_sv_selection_and_association/05_candidate_genotypability/README.md) | Short-read genotypability and recovery of the final assembly-derived SV candidates. |
| T037 | [05_complex_regions/01_SCRs/](../05_complex_regions/01_SCRs/README.md) | Provenance of complexity annotations and construction of the final SCR intervals. |
| T039 | [05_complex_regions/02_structural_haplotype/Statistics_and_Visualization/](../05_complex_regions/02_structural_haplotype/Statistics_and_Visualization/README.md) | Structural-haplotype population differentiation and automated/manual classification comparisons. |
| T038 | [05_complex_regions/02_structural_haplotype/Struc_hap/](../05_complex_regions/02_structural_haplotype/Struc_hap/README.md) | Uniform structural-haplotype refinement with PGR-TK and the existing refinement implementation. |
| T040, T041 | [05_complex_regions/02_structural_haplotype/flank_ld/](../05_complex_regions/02_structural_haplotype/flank_ld/README.md) | Median cross-flank SNP r-squared and global/local background comparisons. Multiallelic block D-prime and matched-background comparisons across SCR flanks. |
| T042 | [05_complex_regions/02_structural_haplotype/flank_ld/sd_validation/](../05_complex_regions/02_structural_haplotype/flank_ld/sd_validation/README.md) | Response-only segmental-duplication flanking-LD and SD/SCR overlap validation. |
| T043 | [05_complex_regions/03_gene_conversion/](../05_complex_regions/03_gene_conversion/README.md) | Shared detection and summarization of interlocus gene conversion across SCRs. |
| T046 | [05_complex_regions/04_locus_case_studies/16p12_2/](../05_complex_regions/04_locus_case_studies/16p12_2/README.md) | Structural haplotypes, carrier LD and flanking phylogenies at 16p12.2. |
| T047 | [05_complex_regions/04_locus_case_studies/8q21_2/](../05_complex_regions/04_locus_case_studies/8q21_2/README.md) | Repeat architecture and methylation evidence at the 8q21.2 VNTR locus. |
| T044, T045 | [05_complex_regions/04_locus_case_studies/acot1_acot2/](../05_complex_regions/04_locus_case_studies/acot1_acot2/README.md) | ACOT1/ACOT2 structural haplotypes, cross-species copy number and breakpoint evolution. ACOT1/ACOT2 BetaScan, deletion-linked LD and supporting read evidence. |
| T048 | [05_complex_regions/04_locus_case_studies/alpha_globin/](../05_complex_regions/04_locus_case_studies/alpha_globin/README.md) | Alpha-globin structural haplotypes, gene conversion, chimeric alleles and ORF annotations. |
| T049 | [06_genotyping_panel/00_panel_design/](../06_genotyping_panel/00_panel_design/README.md) | Shared donor/test sample design for controlled PanGenie and Locityper panels. |
| T050 | [06_genotyping_panel/01_pangenie/](../06_genotyping_panel/01_pangenie/README.md) | Full-panel and leave-one-out PanGenie genotyping, filtering and result summaries. |
| T051 | [06_genotyping_panel/01_pangenie/controlled_panels/](../06_genotyping_panel/01_pangenie/controlled_panels/README.md) | Controlled-panel PanGenie representation, recovery and genotype accuracy comparisons. |
| T053 | [06_genotyping_panel/02_locityper/](../06_genotyping_panel/02_locityper/README.md) | Locityper locus-level evaluation and classification of challenging medically relevant genes. |
| T052 | [06_genotyping_panel/02_locityper/controlled_panels/](../06_genotyping_panel/02_locityper/controlled_panels/README.md) | Controlled-panel Locityper quality, haplotype availability and effect attribution. |
| T054 | [06_genotyping_panel/02_locityper/robustness/](../06_genotyping_panel/02_locityper/robustness/README.md) | Sample-split, threshold-sensitivity and bootstrap checks of locus classifications. |
| T005 | [docs/](README.md) | Repository navigation and the directory-to-task index. |
| T004 | [envs/](../envs/README.md) | Software versions and reproducible execution environments for the study workflows. |
| T003 | [resources/](../resources/README.md) | Shared sample/subset manifests, reference-resource versions and accessibility-mask inventories. |

## Complete directory inventory

The [TSV index](directory_index.tsv) includes every tracked directory, its README and the related task IDs. Directories with existing files retain those files; new scaffolds contain a short README only.

| Directory | Task IDs | File status |
| --- | --- | --- |
| [./](../README.md) | T001 | Existing files retained |
| [01_pangenome_ld/](../01_pangenome_ld/README.md) | T006, T007, T008, T009, T010, T011, T012, T013 | Existing files retained |
| [01_pangenome_ld/01_variant_calling/](../01_pangenome_ld/01_variant_calling/README.md) | T006, T007, T008 | Existing files retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/](../01_pangenome_ld/01_variant_calling/01_short_read/README.md) | — | Existing files retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/config/](../01_pangenome_ld/01_variant_calling/01_short_read/config/README.md) | — | Existing files retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/reference/](../01_pangenome_ld/01_variant_calling/01_short_read/reference/README.md) | — | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/resources/](../01_pangenome_ld/01_variant_calling/01_short_read/resources/README.md) | — | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/resources/01_hg38/](../01_pangenome_ld/01_variant_calling/01_short_read/resources/01_hg38/README.md) | — | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/resources/02_chm13v2/](../01_pangenome_ld/01_variant_calling/01_short_read/resources/02_chm13v2/README.md) | — | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/01_short_read/scripts/](../01_pangenome_ld/01_variant_calling/01_short_read/scripts/README.md) | — | Existing files retained |
| [01_pangenome_ld/01_variant_calling/02_pangenome_assembly/](../01_pangenome_ld/01_variant_calling/02_pangenome_assembly/README.md) | T006 | Existing files retained |
| [01_pangenome_ld/01_variant_calling/02_pangenome_assembly/01_primary/](../01_pangenome_ld/01_variant_calling/02_pangenome_assembly/01_primary/README.md) | — | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/02_pangenome_assembly/02_vcfwave_full_decomposition/](../01_pangenome_ld/01_variant_calling/02_pangenome_assembly/02_vcfwave_full_decomposition/README.md) | T006 | Existing documentation retained |
| [01_pangenome_ld/01_variant_calling/03_validation/](../01_pangenome_ld/01_variant_calling/03_validation/README.md) | T007, T008 | Directory scaffold |
| [01_pangenome_ld/01_variant_calling/03_validation/01_matched_callsets/](../01_pangenome_ld/01_variant_calling/03_validation/01_matched_callsets/README.md) | T007 | Directory scaffold |
| [01_pangenome_ld/01_variant_calling/03_validation/02_private_snp_hifi/](../01_pangenome_ld/01_variant_calling/03_validation/02_private_snp_hifi/README.md) | T008 | Directory scaffold |
| [01_pangenome_ld/02_phasing/](../01_pangenome_ld/02_phasing/README.md) | T009, T010, T011 | Existing files retained |
| [01_pangenome_ld/02_phasing/01_in_panel/](../01_pangenome_ld/02_phasing/01_in_panel/README.md) | — | Existing files retained |
| [01_pangenome_ld/02_phasing/02_out_of_panel/](../01_pangenome_ld/02_phasing/02_out_of_panel/README.md) | — | Existing files retained |
| [01_pangenome_ld/02_phasing/03_pedigree_concordance/](../01_pangenome_ld/02_phasing/03_pedigree_concordance/README.md) | T009 | Directory scaffold |
| [01_pangenome_ld/02_phasing/04_matched_callset_rephasing/](../01_pangenome_ld/02_phasing/04_matched_callset_rephasing/README.md) | T010 | Directory scaffold |
| [01_pangenome_ld/02_phasing/05_trio_hic_comparison/](../01_pangenome_ld/02_phasing/05_trio_hic_comparison/README.md) | T011 | Directory scaffold |
| [01_pangenome_ld/03_ld_structure/](../01_pangenome_ld/03_ld_structure/README.md) | T012, T013 | Existing files retained |
| [01_pangenome_ld/03_ld_structure/01_ld_decay/](../01_pangenome_ld/03_ld_structure/01_ld_decay/README.md) | — | Existing files retained |
| [01_pangenome_ld/03_ld_structure/02_haploblock/](../01_pangenome_ld/03_ld_structure/02_haploblock/README.md) | T012 | Existing files retained |
| [01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/](../01_pangenome_ld/03_ld_structure/03_sv_centric_linkage/README.md) | T013 | Existing files retained |
| [02_recombination_map/](../02_recombination_map/README.md) | T014, T015, T016, T017, T018, T019 | Existing files retained |
| [02_recombination_map/01_recombination_map/](../02_recombination_map/01_recombination_map/README.md) | — | Existing files retained |
| [02_recombination_map/02_prdm9_genotyping/](../02_recombination_map/02_prdm9_genotyping/README.md) | T018 | Existing files retained |
| [02_recombination_map/03_recombination_landscape_analysis/](../02_recombination_map/03_recombination_landscape_analysis/README.md) | T014, T015, T016, T017 | Existing files retained |
| [02_recombination_map/03_recombination_landscape_analysis/inversion_controls/](../02_recombination_map/03_recombination_landscape_analysis/inversion_controls/README.md) | T016 | Directory scaffold |
| [02_recombination_map/03_recombination_landscape_analysis/inversion_stratification/](../02_recombination_map/03_recombination_landscape_analysis/inversion_stratification/README.md) | T017 | Directory scaffold |
| [02_recombination_map/03_recombination_landscape_analysis/map_comparison/](../02_recombination_map/03_recombination_landscape_analysis/map_comparison/README.md) | T014 | Directory scaffold |
| [02_recombination_map/03_recombination_landscape_analysis/sd_cluster_aware/](../02_recombination_map/03_recombination_landscape_analysis/sd_cluster_aware/README.md) | T015 | Directory scaffold |
| [02_recombination_map/04_B_allele_rate/](../02_recombination_map/04_B_allele_rate/README.md) | T019 | Existing files retained |
| [03_arg_selection/](../03_arg_selection/README.md) | T020, T021, T022, T023, T024 | Existing files retained |
| [03_arg_selection/01_arg_construction/](../03_arg_selection/01_arg_construction/README.md) | T020 | Existing files retained |
| [03_arg_selection/01_arg_construction/config/](../03_arg_selection/01_arg_construction/config/README.md) | — | Existing files retained |
| [03_arg_selection/02_positive_selection/](../03_arg_selection/02_positive_selection/README.md) | T021 | Existing files retained |
| [03_arg_selection/03_balancing_selection/](../03_arg_selection/03_balancing_selection/README.md) | T022 | Existing files retained |
| [03_arg_selection/04_sv_signatures_dolores/](../03_arg_selection/04_sv_signatures_dolores/README.md) | T023 | Directory scaffold |
| [03_arg_selection/diagnostics/](../03_arg_selection/diagnostics/README.md) | T024 | Directory scaffold |
| [03_arg_selection/diagnostics/sv_point_encoding/](../03_arg_selection/diagnostics/sv_point_encoding/README.md) | T024 | Directory scaffold |
| [04_sv_selection_and_association/](../04_sv_selection_and_association/README.md) | T002, T025, T026, T027, T028, T029, T030, T031, T032, T033, T034, T035, T036 | Existing files retained |
| [04_sv_selection_and_association/00_sv_allele_polorization/](../04_sv_selection_and_association/00_sv_allele_polorization/README.md) | T025 | Existing files retained |
| [04_sv_selection_and_association/00_sv_allele_polorization/01_inference/](../04_sv_selection_and_association/00_sv_allele_polorization/01_inference/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/00_sv_allele_polorization/02_preprocessing/](../04_sv_selection_and_association/00_sv_allele_polorization/02_preprocessing/README.md) | T025 | Directory scaffold |
| [04_sv_selection_and_association/01_selection_scan/](../04_sv_selection_and_association/01_selection_scan/README.md) | T026 | Existing files retained |
| [04_sv_selection_and_association/01_selection_scan/01_PBS/](../04_sv_selection_and_association/01_selection_scan/01_PBS/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/01_selection_scan/02_nSL/](../04_sv_selection_and_association/01_selection_scan/02_nSL/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/01_selection_scan/03_iHH12/](../04_sv_selection_and_association/01_selection_scan/03_iHH12/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/01_selection_scan/04_XP-nSL/](../04_sv_selection_and_association/01_selection_scan/04_XP-nSL/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/01_selection_scan/05_XP-EHH/](../04_sv_selection_and_association/01_selection_scan/05_XP-EHH/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/](../04_sv_selection_and_association/02_functional_relevance/README.md) | T031, T032, T033, T034, T035, T036 | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/01_GnomAD/](../04_sv_selection_and_association/02_functional_relevance/01_GnomAD/README.md) | T031 | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/02_1KCP/](../04_sv_selection_and_association/02_functional_relevance/02_1KCP/README.md) | T032 | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/03_1KGP_1019_ONT/](../04_sv_selection_and_association/02_functional_relevance/03_1KGP_1019_ONT/README.md) | — | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/04_UKB_WAS/](../04_sv_selection_and_association/02_functional_relevance/04_UKB_WAS/README.md) | T034 | Existing files retained |
| [04_sv_selection_and_association/02_functional_relevance/05_ld_and_gene_enrichment/](../04_sv_selection_and_association/02_functional_relevance/05_ld_and_gene_enrichment/README.md) | T033 | Directory scaffold |
| [04_sv_selection_and_association/02_functional_relevance/06_selected_haplotypes/](../04_sv_selection_and_association/02_functional_relevance/06_selected_haplotypes/README.md) | T035 | Directory scaffold |
| [04_sv_selection_and_association/02_functional_relevance/07_breakpoint_repeat_validation/](../04_sv_selection_and_association/02_functional_relevance/07_breakpoint_repeat_validation/README.md) | T036 | Directory scaffold |
| [04_sv_selection_and_association/03_demographic_calibration/](../04_sv_selection_and_association/03_demographic_calibration/README.md) | T027, T028 | Directory scaffold |
| [04_sv_selection_and_association/03_demographic_calibration/01_null_model/](../04_sv_selection_and_association/03_demographic_calibration/01_null_model/README.md) | T027 | Directory scaffold |
| [04_sv_selection_and_association/03_demographic_calibration/02_calibration_and_fdr/](../04_sv_selection_and_association/03_demographic_calibration/02_calibration_and_fdr/README.md) | T028 | Directory scaffold |
| [04_sv_selection_and_association/04_independent_replication/](../04_sv_selection_and_association/04_independent_replication/README.md) | T029 | Directory scaffold |
| [04_sv_selection_and_association/05_candidate_genotypability/](../04_sv_selection_and_association/05_candidate_genotypability/README.md) | T030 | Directory scaffold |
| [05_complex_regions/](../05_complex_regions/README.md) | T037, T038, T039, T040, T041, T042, T043, T044, T045, T046, T047, T048 | Existing files retained |
| [05_complex_regions/01_SCRs/](../05_complex_regions/01_SCRs/README.md) | T037 | Existing files retained |
| [05_complex_regions/02_structural_haplotype/](../05_complex_regions/02_structural_haplotype/README.md) | T038, T039, T040, T041, T042 | Existing files retained |
| [05_complex_regions/02_structural_haplotype/Curation/](../05_complex_regions/02_structural_haplotype/Curation/README.md) | — | Existing documentation retained |
| [05_complex_regions/02_structural_haplotype/PGRTK/](../05_complex_regions/02_structural_haplotype/PGRTK/README.md) | — | Existing files retained |
| [05_complex_regions/02_structural_haplotype/Statistics_and_Visualization/](../05_complex_regions/02_structural_haplotype/Statistics_and_Visualization/README.md) | T039 | Existing files retained |
| [05_complex_regions/02_structural_haplotype/Struc_hap/](../05_complex_regions/02_structural_haplotype/Struc_hap/README.md) | T038 | Existing files retained |
| [05_complex_regions/02_structural_haplotype/Struc_hap/scripts/](../05_complex_regions/02_structural_haplotype/Struc_hap/scripts/README.md) | — | Existing files retained |
| [05_complex_regions/02_structural_haplotype/flank_ld/](../05_complex_regions/02_structural_haplotype/flank_ld/README.md) | T040, T041, T042 | Existing files retained |
| [05_complex_regions/02_structural_haplotype/flank_ld/sd_validation/](../05_complex_regions/02_structural_haplotype/flank_ld/sd_validation/README.md) | T042 | Directory scaffold |
| [05_complex_regions/03_dolores/](../05_complex_regions/03_dolores/README.md) | — | Existing files retained |
| [05_complex_regions/03_gene_conversion/](../05_complex_regions/03_gene_conversion/README.md) | T043 | Directory scaffold |
| [05_complex_regions/04_locus_case_studies/](../05_complex_regions/04_locus_case_studies/README.md) | T044, T045, T046, T047, T048 | Directory scaffold |
| [05_complex_regions/04_locus_case_studies/16p12_2/](../05_complex_regions/04_locus_case_studies/16p12_2/README.md) | T046 | Directory scaffold |
| [05_complex_regions/04_locus_case_studies/8q21_2/](../05_complex_regions/04_locus_case_studies/8q21_2/README.md) | T047 | Directory scaffold |
| [05_complex_regions/04_locus_case_studies/acot1_acot2/](../05_complex_regions/04_locus_case_studies/acot1_acot2/README.md) | T044, T045 | Directory scaffold |
| [05_complex_regions/04_locus_case_studies/alpha_globin/](../05_complex_regions/04_locus_case_studies/alpha_globin/README.md) | T048 | Directory scaffold |
| [06_genotyping_panel/](../06_genotyping_panel/README.md) | T049, T050, T051, T052, T053, T054 | Existing files retained |
| [06_genotyping_panel/00_panel_design/](../06_genotyping_panel/00_panel_design/README.md) | T049 | Directory scaffold |
| [06_genotyping_panel/01_pangenie/](../06_genotyping_panel/01_pangenie/README.md) | T050, T051 | Existing files retained |
| [06_genotyping_panel/01_pangenie/controlled_panels/](../06_genotyping_panel/01_pangenie/controlled_panels/README.md) | T051 | Existing files retained |
| [06_genotyping_panel/01_pangenie/controlled_panels/tests/](../06_genotyping_panel/01_pangenie/controlled_panels/tests/README.md) | — | Existing files retained |
| [06_genotyping_panel/02_locityper/](../06_genotyping_panel/02_locityper/README.md) | T052, T053, T054 | Existing files retained |
| [06_genotyping_panel/02_locityper/controlled_panels/](../06_genotyping_panel/02_locityper/controlled_panels/README.md) | T052 | Directory scaffold |
| [06_genotyping_panel/02_locityper/revision_analysis/](../06_genotyping_panel/02_locityper/revision_analysis/README.md) | — | Existing files retained |
| [06_genotyping_panel/02_locityper/revision_analysis/tests/](../06_genotyping_panel/02_locityper/revision_analysis/tests/README.md) | — | Existing files retained |
| [06_genotyping_panel/02_locityper/robustness/](../06_genotyping_panel/02_locityper/robustness/README.md) | T054 | Directory scaffold |
| [docs/](README.md) | T005 | Directory scaffold |
| [envs/](../envs/README.md) | T004 | Directory scaffold |
| [resources/](../resources/README.md) | T003 | Directory scaffold |
| [scripts/](../scripts/README.md) | T002, T003, T004, T005 | Directory scaffold |

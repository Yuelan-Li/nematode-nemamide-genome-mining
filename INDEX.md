# Nematode nemamide genome mining

This repository contains the analysis scripts, gene prediction models and figure data for the study of nemamide biosynthesis in nematodes. Start with the [workflow overview](README.md) or go directly to the [analysis commands](scripts/Readme.md).

## Find the files for an analysis

| Analysis | Where to start | What the files contain |
| --- | --- | --- |
| Genome annotation | [Training workflow](scripts/augustus_model_construction/Readme.md) · [Models](src/models/) | AUGUSTUS training material, trained parameters and PKS and NRPS profile HMMs. |
| Protein curation | [Selection lists](results/0_protein_dataset/) · [Trimming script](scripts/analyzing/trim_others_terminals.py) | The lists identify proteins selected for review. The script uses domain boundaries to determine whether to shorten either end. |
| A and C domain trees | [Genus representatives](results/3_genera_representative/) · [Domain extraction](src/annotation/) | Representative protein IDs and scripts for extracting adenylation (A) and condensation (C) domains. Section 6 of the analysis commands describes the reference sequences and alignments. |
| PKS and NRPS protein trees | [PKS IDs](results/7_pks/pks_for_tree.list) · [NRPS IDs](results/8_nrps/nrps_for_tree.list) | The 71 PKS and 67 NRPS proteins used in the two protein trees. Section 7 describes alignment, tree inference and plotting. |
| Figure panels | [Plotting scripts](scripts/plotting/) · [Figure data](paper/paper_data/) | Detection and assessment tables, domain annotations, tree tip order, chromatograms and UV data. |

The [Zenodo dataset](https://doi.org/10.5281/zenodo.25337151) contains the four phylogenetic trees. Use `fig_rec_tree.R` for the protein trees and `fig_A_tree.R` and `fig_C_tree.R` for the domain trees. The two `*_trim.list` files concern protein termini. The `trimal` label in the domain tree filenames refers to filtering alignment columns.

## Repository tree

Paths are relative to the repository root. The tree lists the files tracked here. The analysis commands also refer to external inputs and files generated during a run.

```text
nematode-nemamide-genome-mining/
├── .gitignore
├── fig_config.yml                           Figure paths and rendering settings
├── INDEX.md                                 Guide to the repository and associated data
├── LICENSE
├── R_installed_packages_versions.tsv        R package versions
├── README.md                                Project overview and software versions
├── requirements.txt
├── docs/                                    Genome mining and AUGUSTUS training diagrams
│   ├── 1_genome_mining_overview.png
│   └── 2_augustus_model_training.png
├── paper/
│   └── paper_data/                          Tables and experimental data for figures
│       ├── beta_ala_340.txt
│       ├── CS34_EXTRACT_260nm.txt
│       ├── Data_assessment.xlsx
│       ├── DL-Asp_384.txt
│       ├── genus_annotation_file.txt
│       ├── genus_map.txt
│       ├── id2genus.txt
│       ├── L-Asp_384.txt
│       ├── nemA_UV.txt
│       ├── nemamide_detection.xlsx
│       ├── nemC_384.txt
│       ├── nemC_UV.txt
│       ├── nemE_340.txt
│       ├── nemE_384.txt
│       ├── nemE_UV.txt
│       ├── nrps_67_interproscan_results_merged.tsv
│       ├── pks_71_interproscan_results_merged.tsv
│       ├── proteinID2genus.txt
│       ├── proteinID2species.txt
│       └── rec_tree/                        Tip order for protein domain diagrams
│           ├── nrps_67_aligned_mafft.fasta20251002-2152_tip_order.tsv
│           └── pks_71_aligned_mafft.fasta20251002-2134_tip_order.tsv
├── resources/                               Domain rules and identifier mappings
│   ├── domain_mapping.csv
│   ├── genome_name_map.txt
│   ├── merge_rules.txt
│   ├── proteinID2genus.txt
│   └── proteinID2species.txt
├── results/                                 Selected analysis inputs and outputs
│   ├── 0_protein_dataset/                   IDs selected for terminal trimming
│   │   ├── nrps_trim.list
│   │   └── pks_trim.list
│   ├── 2_bigscape/                          Protein selection for BiG-SCAPE
│   │   └── PKS-NRPS_for_bigscape.txt
│   ├── 3_genera_representative/             Genus representative IDs
│   │   ├── NRPS-R.txt
│   │   └── PKS-R.txt
│   ├── 4_C_domain/                          Condensation domain labels
│   │   └── C_domains_classified.ID2genus.txt
│   ├── 5_A_domain/                          Adenylation domain labels and specificity data
│   │   ├── A_domains_classified.ID2genus.txt
│   │   └── sc/                              Substrate and selectivity code tables
│   │       ├── known_substrates.csv
│   │       ├── selectivity_code_clusto_nematode.csv
│   │       └── selectivity_code_clusto_nematode_for_weblogo_4_group.csv
│   ├── 7_pks/                               71 PKS proteins selected for the tree
│   │   └── pks_for_tree.list
│   ├── 8_nrps/                              67 NRPS proteins selected for the tree
│   │   └── nrps_for_tree.list
│   └── 10_pattern/                          Tip order for domain pattern plots
│       ├── nrps_tree_CA_tip_order.tsv
│       └── pks_tree_2KS_tip_order.tsv
├── scripts/                                 Analysis and figure generation
│   ├── 20250831_run_gm.sh
│   ├── 20250901_run_gm.sh
│   ├── GCA_943737045.1.log
│   ├── GCA_947359475.1.log
│   ├── Readme.md                            Analysis commands in study order
│   ├── analyzing/                           Protein selection, trimming and domain analysis
│   │   ├── analyze_freq_selectivity_code.R
│   │   ├── bigscape_plot.py
│   │   ├── extract_fasta_by_id.py
│   │   ├── extract_selectivity_code.py
│   │   ├── generate_pseudo_gbk.py
│   │   └── trim_others_terminals.py
│   ├── augustus_model_construction/         AUGUSTUS training data and configuration
│   │   ├── all_training.gb
│   │   ├── maker_conf.sh
│   │   ├── maker_conf.sh.bak
│   │   ├── prepare_gene_files_from_11_genomes.sh
│   │   └── Readme.md
│   ├── list/
│   │   └── 20250831_5_genomes.list
│   ├── plotting/                            R scripts for individual figures
│   │   ├── fig_A_substrate_pca.R
│   │   ├── fig_A_tree.R
│   │   ├── fig_barplot_detection.R
│   │   ├── fig_C_tree.R
│   │   ├── Fig_data_assessment.R
│   │   ├── fig_domains_for_checking.R
│   │   ├── fig_domains_for_rec_tree.R
│   │   ├── fig_extract_HPLC.R
│   │   ├── fig_KS_tree.R
│   │   ├── fig_legend_for_bigscape.R
│   │   ├── fig_lifestyle_yes_only.R
│   │   ├── fig_marfey_asp.R
│   │   ├── fig_marfey_beta_ala.R
│   │   ├── fig_nemamide_lifestyle_busco_suborder.R
│   │   ├── fig_nrps_domain_diagram.R
│   │   ├── fig_plot_uv.R
│   │   ├── fig_rec_tree.R
│   │   ├── fig_tree_semicircle.R
│   │   ├── fig_weblogo.R
│   │   ├── plot_A_tree.R
│   │   ├── plot_crosstalk.R
│   │   ├── plot_crosstalk_pie.R
│   │   ├── plot_KS_tree.R
│   │   ├── plot_pks_tree_pattern.R
│   │   ├── plot_tree_crosstalk.R
│   │   └── plot_tree_crosstalk_read_number.R
│   └── repeat_lib_construction/             Repeat library workflow
│       ├── 0_BuildDatabase.sh
│       ├── 1_run_repeatmodel.sh
│       └── Readme.md
└── src/                                     Shared code and trained models
    ├── annotation/                          Annotation and domain extraction
    │   ├── common.sh
    │   ├── corrected_interpro_domains.py
    │   ├── extract_and_plot_gene_domain.py
    │   ├── extract_classified_A_domains.py
    │   ├── extract_classified_C_domains.py
    │   ├── extract_classified_KS_domains.py
    │   ├── main.sh
    │   ├── merge_domain.sh
    │   ├── merged_interpro_domains.py
    │   ├── plot_interpro_domains_1_species.R
    │   ├── run_annotation.sh
    │   ├── run_processing.sh
    │   └── strip_merged_for_plot.py
    ├── models/                              Profile HMMs and AUGUSTUS models
    │   ├── nrps_model.hmm
    │   ├── pan_nematode.tar.gz
    │   ├── pks_model.hmm
    │   └── pan_nematode_v2/                 AUGUSTUS parameter files
    │       ├── pan_nematode_v2_exon_probs.pbl
    │       ├── pan_nematode_v2_igenic_probs.pbl
    │       ├── pan_nematode_v2_intron_probs.pbl
    │       ├── pan_nematode_v2_metapars.cfg
    │       ├── pan_nematode_v2_metapars.cgp.cfg
    │       ├── pan_nematode_v2_metapars.utr.cfg
    │       ├── pan_nematode_v2_parameters.cfg
    │       ├── pan_nematode_v2_parameters.cfg.orig1
    │       └── pan_nematode_v2_weightmatrix.txt
    ├── R/                                   Shared plotting functions
    │   └── fig_bootstrap.R
    └── repeat_lib_construction/
        ├── 0_BuildDatabase.sh
        ├── 1_run_repeatmodel.sh
        └── Readme.md
```

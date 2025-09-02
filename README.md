# Nematode Nemamide Genome Mining

Genome mining of nemamide PKS/NRPS across nematodes using a reproducible **RepeatMasker → BUSCO → MAKER/Augustus/GeneMark → EVM → HMMER → InterProScan** pipeline, with curated integrity checks and domain analysis.

---

## Workflow

<p align="center">
  <img src="docs/1_genome_mining_overview.png" alt="Workflow for nematode genome annotation and nemamide mining" width="500">
</p>

**Figure:** Overall workflow for nematode genome annotation and nemamide gene discovery.

---

## Steps

1. **Genome preprocessing**
   - Collect nematode genomes from NCBI or other repositories
   - Repeat masking with **RepeatMasker** （using repeat library, see `scripts/repeat_lib_construction/Readme.md` for libary constructing details）
   - Genome quality check using **BUSCO**

2. **Annotation**
   - Use **MAKER** for genome annotation
   - Integrate predictions from **GeneMark-ES** and **Augustus** （using the nemamide-optimized Augustus model, see `scripts/augustus_model_construction/README.md` for model building details）
   - Combine evidence with **EVidenceModeler (EVM)** (weights: Augustus:5, GeneMark:2)

3. **Gene mining**
   - Search for candidate genes with **HMMER/Hmmsearch**
   - Extract **nemamide genes**

4. **Domain analysis**
   - Annotate domains with **InterProScan** 
   - Perform PKS/NRPS domain mapping and classification
   - Extract KS/A/C domains for intensive analysis
     (see `/wormg/20250829-nemamide_project/scripts/analyzing_and_plotting/README.md` for downstream analysis and plotting)
---

## Repository Map

| Path            | Purpose                                                 |
|-----------------|---------------------------------------------------------|
| `data/`         | Raw/downloaded inputs (keep only small examples)        |
| `docs/`         | Documentation & figures (e.g., `docs/pipeline.png`)     |
| `resources/`    | Reference DBs, mapping files, HMM/Pfam models           |
| `results/`      | Output samples (large final outputs are excluded)       |
| `scripts/`      | Runnable scripts (Bash/Python/R), logs, helper lists    |
| `src/`          | Reusable source code (annotation/models/plotting)       |
| `.gitignore`    | Git ignore rules                                        |
| `LICENSE`       | License                                                 |
| `README.md`     | Project overview                                        |

---

## Requirements

need to be updated when I finished all:

This code was tested in the following environment:

   Bio==1.8.0;
   biopython==1.85;
   matplotlib==3.10.6;
   pandas==2.3.2

  - NCBI Datasets CLI 16.40.1
  - RepeatModeler 2.0.3
  - RepeatMasker 4.1.3
  - BUSCO 5.8.2
  - MAKER 3.01.04
  - HMMER 3.4
  - InterProScan 5.72
  - Augustus 3.5.0
  - GeneMark-ES 4.72
  - EVidenceModeler 2.1.0


  R
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(tools)
  library(svglite)


R scripts used to create figures for manuscript The Undiscovered Biosynthetic Potential of the Greenland Ice Sheet Microbiome (in prep, by Ate H. Jaarsma)

We used R version 4.1.2 (R Core Team 2021) and the following R packages: ggpubr v. 0.6.0 (Kassambara 2023a), ggsci v. 3.0.0 (Xiao 2023), grateful v. 0.1.11 (Rodríguez-Sánchez, Jackson, and Hutchins 2022), hrbrthemes v. 0.8.0 (Rudis 2020), rstatix v. 0.7.2 (Kassambara 2023b), tidyverse v. 1.3.2 (Wickham et al. 2019), VennDiagram v. 1.7.3 (Chen 2022), viridis v. 0.6.2 (Garnier et al. 2021).

Package citations Chen, Hanbo. 2022. VennDiagram: Generate High-Resolution Venn and Euler Plots. https://CRAN.R-project.org/package=VennDiagram. Garnier, Simon, Ross, Noam, Rudis, Robert, Camargo, et al. 2021. viridis - Colorblind-Friendly Color Maps for r. https://doi.org/10.5281/zenodo.4679424. Kassambara, Alboukadel. 2023a. Ggpubr: ’Ggplot2’ Based Publication Ready Plots. https://CRAN.R-project.org/package=ggpubr. ———. 2023b. Rstatix: Pipe-Friendly Framework for Basic Statistical Tests. https://CRAN.R-project.org/package=rstatix. R Core Team. 2021. R: A Language and Environment for Statistical Computing. Vienna, Austria: R Foundation for Statistical Computing. https://www.R-project.org/. Rodríguez-Sánchez, Francisco, Connor P. Jackson, and Shaurita D. Hutchins. 2022. Grateful: Facilitate Citation of r Packages. https://github.com/Pakillo/grateful. Rudis, Bob. 2020. Hrbrthemes: Additional Themes, Theme Components and Utilities for ’Ggplot2’. https://CRAN.R-project.org/package=hrbrthemes. Wickham, Hadley, Mara Averick, Jennifer Bryan, Winston Chang, Lucy D’Agostino McGowan, Romain François, Garrett Grolemund, et al. 2019. “Welcome to the tidyverse.” Journal of Open Source Software 4 (43): 1686. https://doi.org/10.21105/joss.01686. Xiao, Nan. 2023. Ggsci: Scientific Journal and Sci-Fi Themed Color Palettes for ’Ggplot2’. https://CRAN.R-project.org/package=ggsci.
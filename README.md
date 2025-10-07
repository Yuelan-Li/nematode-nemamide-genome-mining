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
     (see `./scripts/analyzing_and_plotting/README.md` for downstream analysis and plotting)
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


   ## Reproducibility: R Environment

   - R version: 4.4
   - Full list of R packages and versions: [`./R_installed_packages_versions.tsv`](./R_installed_packages_versions.tsv)
   
   ## External Tools
   - MAFFT 7.520
   - Clustal Omega 1.2.4
   - trimAl v1.5
   - IQ-TREE 2.4.0
   - BiG-SCAPE 2.0.0


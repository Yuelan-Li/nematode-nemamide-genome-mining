# Plotting Workflows (`scripts/plotting/`)

This folder contains R scripts for generating figures used in the nemamide project.  

Note: The R scripts require access to source files and data located in the project root. Please run all commands from the project root directory.

Below are usage instructions and example commands.

```bash
# Common env (edit to your machine if needed)
export PROJECT_ROOT="$(git rev-parse --show-toplevel)"
export HOME="/home/lyl"
export R_LIBS_USER="/home/lyl/R/x86_64-pc-linux-gnu-library/4.4"
cd "$PROJECT_ROOT"
```

**Conventions**
- Some tools cannot handle `:` in sequence names. Replace `:` with `-C-` when noted:
  ```bash
  sed 's/:/-C-/g' input.fa > input.safe.fa
  ```

---

## 1. Nematode phylogeny (18S rRNA)

**Input**
- `./paper/paper_data/18SNemaBase.tre`
- `./paper/paper_data/id2genus.txt`
- `./paper/paper_data/genus_annotation_file.txt`

**Cmd**
```bash
Rscript ./scripts/plotting/fig_tree_semicircle.R   ./paper/paper_data/18SNemaBase.tre   ./paper/paper_data/id2genus.txt   ./paper/paper_data/genus_annotation_file.txt   ./paper/paper_data/Fig_2_nemamide_distribution_semicircle_tree
```
---
> Note: 替换序列名中的 `:` 为 `-C-`（若需要）。

## 2. Barplot of nemamide detection

**Input**
- `./paper/paper_data/nemamide_detection.xlsx`

**Cmd**
```bash
Rscript ./scripts/plotting/fig_barplot_detection.R   ./paper/paper_data/nemamide_detection.xlsx   Fig_1_nemamide_detection_stacted_bar_plot_
```
---

## 3. Data assessment

**Input**
- `./paper/paper_data/Data_assessment.xlsx`

**Cmd**
```bash
Rscript ./scripts/plotting/Fig_data_assessment.R   ./paper/paper_data/Data_assessment.xlsx   Fig_2_data_assessment   All_data

Rscript ./scripts/plotting/fig_nemamide_lifestyle_busco_suborder.R   ./paper/paper_data/Data_assessment.xlsx   Fig_2_data_assessment   Nemamide

Rscript ./scripts/plotting/fig_lifestyle_yes_only.R   ./paper/paper_data/Data_assessment.xlsx   Fig_2_data_assessment   Nemamide
```
---
## 4. Protein collection (NRPS/PKS)
### 4.1 InterProScan (before trim)
```bash
cd "$PROJECT_ROOT/results/0_protein_dataset"

# NRPS
/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i nrps_197_extracted.fasta   -f tsv -o nrps_197_extracted_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY   -goterms -iprlookup -pa

# PKS
/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i pks_206_extracted.fasta   -f tsv -o pks_206_extracted_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY   -goterms -iprlookup -pa
```

### 4.2 Merge domains
```bash
sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  pks_206_extracted_interproscan_results.tsv pks
sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  nrps_197_extracted_interproscan_results.tsv nrps
```

### 4.3 Plot domain structures (before trim)
```bash
Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/0_protein_dataset/nrps_interproscan_results_merged.tsv"   --base nrps_before_trim --label protein

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/0_protein_dataset/pks_interproscan_results_merged.tsv"   --base pks_before_trim --label protein
```

### 4.4 Trim terminals
```bash
python3 "$PROJECT_ROOT/scripts/analyzing/trim_others_terminals.py"   --fasta nrps_197_extracted.fasta   --tsv   nrps_interproscan_results_merged.tsv   --id-list nrps_trim.list   --out-fasta "$PROJECT_ROOT/results/1_trimed_protein/nrps_197_extracted_proteins.trim.fasta"   --log nrps_trim_report.tsv

python3 "$PROJECT_ROOT/scripts/analyzing/trim_others_terminals.py"   --fasta pks_206_extracted.fasta   --tsv   pks_interproscan_results_merged.tsv   --id-list pks_trim.list   --out-fasta "$PROJECT_ROOT/results/1_trimed_protein/pks_206_extracted_proteins.trim.fasta"   --log pks_trim_report.tsv
```

### 4.5 InterProScan (after trim)
```bash
cd "$PROJECT_ROOT/results/1_trimed_protein"
grep -c ">" nrps_197_extracted_proteins.trim.fasta
grep -c ">" pks_206_extracted_proteins.trim.fasta

#here I missed some sequence so added them manually.

/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i nrps_198_extracted_proteins.trim.fasta   -f tsv -o nrps_198_extracted_proteins.trim_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY   -goterms -iprlookup -pa

/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i pks_207_extracted_proteins.trim.fasta   -f tsv -o pks_207_extracted_proteins.trim_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY   -goterms -iprlookup -pa
```

### 4.6 Merge & plot (after trim)
```bash
sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  nrps_198_extracted_proteins.trim_interproscan_results.tsv nrps
sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  pks_207_extracted_proteins.trim_interproscan_results.tsv pks

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/1_trimed_protein/nrps_interproscan_results_merged.tsv"   --base nrps_198- --label protein

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/1_trimed_protein/pks_interproscan_results_merged.tsv"   --base pks_207- --label protein
```

---


---
## 5. BiG-SCAPE analysis
### 5.1 Pseudo-BGC from PKS/NRPS
```bash
cd "$PROJECT_ROOT/results/2_bigscape"

python3 "$PROJECT_ROOT/scripts/analyzing/generate_pseudo_gbk.py"   PKS-NRPS_for_bigscape.txt   ../../1_trimed_protein/pks_207_extracted_proteins.trim.fasta   ../../1_trimed_protein/nrps_198_extracted_proteins.trim.fasta   ../../1_trimed_protein/pks_interproscan_results_merged.tsv   ../../1_trimed_protein/nrps_interproscan_results_merged.tsv
```

### 5.2 Run BiG-SCAPE
```bash
conda activate bigscape2
nohup bigscape cluster   --input-dir  "$PROJECT_ROOT/results/2_bigscape/bigscape_20250914/pseudo_bgc_gbk"   --output-dir "$PROJECT_ROOT/results/2_bigscape/20250921_output"   --cores 40 --mix   --gcf-cutoffs 0.3,0.35,0.4,0.45,0.5,0.55   --include-singletons --hybrids-off --force-gbk --include-gbk .gbk   --pfam-path /home/soft/hmmer-3.4/Pfam-A.hmm   > bigscape_20250921.log 2>&1 &
tar czvf 20250921_output.tar.gz 20250921_output
```

### 5.3 Legend
```bash
Rscript ./scripts/plotting/fig_legend_for_bigscape.R   legend_pks_nrps_onecol --ncol=1 --point_size=3 --text_size=8 --row_gap=1.3
```

---

## 6. Representatives per genus & domain trees
### 6.1 Extract representatives
```bash
# By ID
cd ./results/3_genera_representative
python3 "$PROJECT_ROOT/scripts/analyzing/extract_fasta_by_id.py" PKS-R.txt  ../1_trimed_protein/pks_206_extracted_proteins.trim.fasta pks_75_extracted.fasta
python3 "$PROJECT_ROOT/scripts/analyzing/extract_fasta_by_id.py" NRPS-R.txt ../1_trimed_protein/nrps_197_extracted_proteins.trim.fasta nrps_73_extracted.fasta
```

### 6.2 InterProScan & merge
```bash
/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh -i nrps_73_extracted.fasta -f tsv -o nrps_73_extracted_proteins_interproscan_results.tsv -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa
/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh -i pks_76_extracted.fasta  -f tsv -o pks_76_extracted_proteins_interproscan_results.tsv  -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa

sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  nrps_73_extracted_proteins_interproscan_results.tsv nrps
sh "$PROJECT_ROOT/src/annotation/merge_domain.sh"  pks_76_extracted_proteins_interproscan_results.tsv  pks
```

### 6.3 Overview plots
```bash
Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/3_genera_representative/nrps_interproscan_results_merged.tsv"   --base nrps_73_genus --label genus

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/3_genera_representative/pks_interproscan_results_merged.tsv"   --base pks_75_genus --label genus

```
### 6.4 Domain trees

#### (1) C domain
```bash
cd ./results/4_C_domain
python3 "$PROJECT_ROOT/src/annotation/extract_classified_C_domains.py"   --pks_tsv ../3_genera_representative/pks_interproscan_results_merged.stripped.tsv   --nrps_tsv ../3_genera_representative/nrps_interproscan_results_merged.stripped.tsv   --pks_fasta ../3_genera_representative/pks_76_extracted.fasta   --nrps_fasta ../3_genera_representative/nrps_73_extracted.fasta   --output_fasta C_domains_classified.fasta

cat "$PROJECT_ROOT/resources/all_C_190411_273.faa" C_domains_classified.fasta > C_domains.fasta
sed 's/:/-C-/g' C_domains.fasta > C_domains.safe.fa

nohup clustalo -i C_domains.safe.fa -o C_aligned_clustalo.fasta --force --threads=24 > clustalo.log 2>&1 &
conda activate trimal
trimal -in C_aligned_clustalo.fasta -out C_aligned_trimal_auto.fasta -automated1
conda deactivate; conda activate iqtree
nohup iqtree -s C_aligned_clustalo.fasta     -m MFP -bb 1000 -nt AUTO > iqtree_C-clusto.log 2>&1 &
nohup iqtree -s C_aligned_trimal_auto.fasta  -m MFP -bb 1000 -nt AUTO > iqtree_C-clusto_trimal.log 2>&1 &

HOME=/home/lyl R_LIBS_USER=/home/lyl/R/x86_64-pc-linux-gnu-library/4.4 Rscript ./scripts/plotting/fig_C_tree.R ./results/4_C_domain/C_aligned_trimal_auto_good_group.fasta.treefile ./results/4_C_domain/C_domains_classified.ID2genus.txt C_domain_tree --size 2
```

#### (2) A domain
```bash
cd ./results/5_A_domain
python3 "$PROJECT_ROOT/src/annotation/extract_classified_A_domains.py"   --pks_tsv ../3_genera_representative/pks_interproscan_results_merged.stripped.tsv   --nrps_tsv ../3_genera_representative/nrps_interproscan_results_merged.stripped.tsv   --pks_fasta ../3_genera_representative/pks_76_extracted.fasta   --nrps_fasta ../3_genera_representative/nrps_73_extracted.fasta   --output_fasta A_domains_classified.fasta

cat "$PROJECT_ROOT/resources/GrsA.fasta" "$PROJECT_ROOT/resources/Known_A.nr70.fasta" A_domains_classified.fasta > A_domains.fasta
sed 's/:/-C-/g' A_domains.fasta > A_domains.safe.fa

nohup clustalo -i A_domains.safe.fa -o A_aligned_clustalo.fasta --force --threads=24 > clustalo.log 2>&1 &
conda activate trimal
trimal -in A_aligned_clustalo.fasta -out A_aligned_trimal_auto.fasta -automated1
conda deactivate; conda activate iqtree
nohup iqtree -s A_aligned_clustalo.fasta    -m MFP -bb 1000 -nt AUTO > iqtree_A-clusto.log 2>&1 &
nohup iqtree -s A_aligned_trimal_auto.fasta -m MFP -bb 1000 -nt AUTO > iqtree_A-clusto_trimal.log 2>&1 &

python3 "$PROJECT_ROOT/scripts/analyzing/extract_selectivity_code.py"   --alignment_file A_aligned_clustalo.fasta   --output_file selectivity_code_clusto.csv

Rscript ./scripts/plotting/fig_A_tree.R   ./results/5_A_domain/A_aligned_trimal_auto_good_group.fasta.treefile   ./results/5_A_domain/A_domains_classified.ID2genus.txt   A_domain_tree --size 2
```
**Working directory**
```bash
cd ./results/5_A_domain
```

**Extract and assemble A-domain sequences**
```bash
python3 "$PROJECT_ROOT/src/annotation/extract_classified_A_domains.py"   --pks_tsv    ../3_genera_representative/pks_interproscan_results_merged.stripped.tsv   --nrps_tsv   ../3_genera_representative/nrps_interproscan_results_merged.stripped.tsv   --pks_fasta  ../3_genera_representative/pks_76_extracted.fasta   --nrps_fasta ../3_genera_representative/nrps_73_extracted.fasta   --output_fasta A_domains_classified.fasta

cat "$PROJECT_ROOT/resources/GrsA.fasta"     "$PROJECT_ROOT/resources/Known_A.nr70.fasta"     A_domains_classified.fasta > A_domains.fasta

# Some tools dislike ':' in sequence names; replace with '-C-'
sed 's/:/-C-/g' A_domains.fasta > A_domains.safe.fa
```

**Multiple sequence alignment and trimming**
```bash
nohup clustalo -i A_domains.safe.fa   -o A_aligned_clustalo.fasta --force --threads=24 > clustalo.log 2>&1 &

conda activate trimal
trimal -in A_aligned_clustalo.fasta -out A_aligned_trimal_auto.fasta -automated1
conda deactivate
```

**Tree building (IQ-TREE)**
```bash
conda activate iqtree
nohup iqtree -s A_aligned_clustalo.fasta    -m MFP -bb 1000 -nt AUTO > iqtree_A-clustal.log 2>&1 &
nohup iqtree -s A_aligned_trimal_auto.fasta -m MFP -bb 1000 -nt AUTO > iqtree_A-trimal.log 2>&1 &
```

**Extract selectivity codes (10-residue specificity code)**
```bash
python3 "$PROJECT_ROOT/scripts/analyzing/extract_selectivity_code.py"   --alignment_file A_aligned_clustalo.fasta   --output_file    selectivity_code_clusto.csv
```

**Optional: export in a subfolder with template**
```bash
mkdir -p ./sc && cd ./sc
python3 "$PROJECT_ROOT/scripts/analyzing/extract_selectivity_code.py"   --alignment_file ../A_aligned_clustalo.fasta   --output_file    selectivity_code_clusto.csv   --template_id    GrsA
cd ..
```

**Render annotated phylogeny**
```bash
Rscript ./scripts/plotting/fig_A_tree.R   ./results/5_A_domain/A_aligned_trimal_auto_good_group.fasta.treefile   ./results/5_A_domain/A_domains_classified.ID2genus.txt   A_domain_tree --size 2
```

**t-SNE / UMAP / PCA (substrate space visualization)**
```bash
# Main: t-SNE (hybrid; w_phys = 3)
Rscript ./scripts/plotting/fig_A_substrate_pca.R   --code   ./results/5_A_domain/sc/selectivity_code_clusto_nematode.csv   --known  ./results/5_A_domain/sc/known_substrates.csv   --base   ./results/5_A_domain/figs/fig_main_tsne_hybrid_w3_p40   --method tsne_hybrid --hybrid_onehot 1.0 --hybrid_phys 3.0   --perp 40 --tsne_iter 1000 --show_genus 0 --seed 123 --size 2.0

# SI: UMAP (hybrid; w_phys = 3)
Rscript ./scripts/plotting/fig_A_substrate_pca.R   --code   ./results/5_A_domain/sc/selectivity_code_clusto_nematode.csv   --known  ./results/5_A_domain/sc/known_substrates.csv   --base   ./results/5_A_domain/figs/figS_umap_hybrid_w3_n50_d020   --method umap_hybrid --hybrid_onehot 1.0 --hybrid_phys 3.0   --umap_n 50 --umap_md 0.20 --show_genus 0 --seed 123 --size 2.0

# SI (backup): PCA (hybrid; w_phys = 3)
Rscript ./scripts/plotting/fig_A_substrate_pca.R   --code   ./results/5_A_domain/sc/selectivity_code_clusto_nematode.csv   --known  ./results/5_A_domain/sc/known_substrates.csv   --base   ./results/5_A_domain/figs/figS_pca_hybrid_w3   --method hybrid --hybrid_onehot 1.0 --hybrid_phys 3.0   --show_genus 0 --seed 123 --size 2.0
```

**WebLogo**
```bash
Rscript ./scripts/plotting/fig_weblogo.R   ./results/5_A_domain/sc/selectivity_code_clusto_nematode_for_weblogo_4_group.csv   5_group_Fig_10_weblogo . 1 . 0.6 4 prob
```
---
#### (3) KS domain
```bash
cd ./results/6_KS_domain
python3 "$PROJECT_ROOT/src/annotation/extract_classified_KS_domains.py"   --pks_tsv ../3_genera_representative/pks_interproscan_results_merged.stripped.tsv   --pks_fasta ../3_genera_representative/pks_76_extracted.fasta   --output_fasta KS_domains_classified.fasta

cd-hit -i all_KS_191020_1877.faa -o all_KS_191020_1877.nr70.fasta -c 0.70 -n 4 -d 0 -T 10 -M 16000
cat "$PROJECT_ROOT/resources/all_KS_191020_1877.nr70.fasta" KS_domains_classified.fasta > KS_domains.fasta
sed 's/:/-C-/g' KS_domains.fasta > KS_domains.safe.fa

nohup clustalo -i KS_domains.safe.fa -o KS_aligned_clustalo.fasta --force --threads=24 > clustalo.log 2>&1 &
conda activate trimal
trimal -in KS_aligned_clustalo.fasta -out KS_aligned_trimal_auto.fasta -automated1
conda deactivate; conda activate iqtree
nohup iqtree -s KS_aligned_clustalo.fasta    -m MFP -bb 1000 -nt AUTO > iqtree_KS-clusto.log 2>&1 &
nohup iqtree -s KS_aligned_trimal_auto.fasta -m MFP -bb 1000 -nt AUTO > iqtree_KS-clusto_trimal.log 2>&1 &

Rscript ./scripts/plotting/plot_KS_tree.R   ./results/6_KS_domain/KS_aligned_trimal_auto_good_group.fasta.treefile   ./results/6_KS_domain/KS_domains_classified.ID2genus_good_group.txt   KS_circ.svg --label_size 0.4

Rscript ./scripts/plotting/fig_KS_tree.R   --tree ./results/6_KS_domain/KS_aligned_trimal_auto_good_group.fasta.treefile   --id2genus ./results/6_KS_domain/KS_domains_classified.ID2genus_good_group.txt   --base Fig_11_KS_tree --size 2 --max_groups 8 --legend_cols 1
```
---

## 7. Rectangular trees for PKS/NRPS proteins

### 7.1 PKS
```bash
cd ./results/7_pks
python3 "$PROJECT_ROOT/scripts/analyzing/extract_fasta_by_id.py"   pks_for_tree.list ../1_trimed_protein/pks_207_extracted_proteins.trim.fasta pks_71_extracted.fasta

/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i pks_71_extracted.fasta -f tsv -o pks_71_extracted_proteins_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa

sh "$PROJECT_ROOT/src/annotation/merge_domain.sh" pks_71_extracted_proteins_interproscan_results.tsv pks

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/7_pks/pks_interproscan_results_merged.tsv"   --base pks_71_genus --label protein

conda activate mafft
nohup mafft --thread 24 --maxiterate 1000 --localpair pks_71_extracted.fasta > pks_71_aligned_mafft.fasta 2> mafft.log &
conda deactivate; conda activate iqtree
nohup iqtree -s pks_71_aligned_mafft.fasta -m MFP -bb 1000 -nt 24 > iqtree_pks.log 2>&1 &
```

**Plot**
```bash
Rscript ./scripts/plotting/fig_rec_tree.R   ./results/7_pks/pks_71_aligned_mafft.fasta.treefile   pks_71_aligned_mafft.fasta   --flip_at '102;103;111;112;113;114;115;116;117;127;105;96;95;79;135;136;137'
```

**Domains for rectangular tree**
```bash
Rscript ./scripts/plotting/fig_domains_for_rec_tree.R   ./paper/paper_data/pks_71_interproscan_results_merged.tsv   ./paper/paper_data/rec_tree/pks_71_aligned_mafft.fasta20251002-2134_tip_order.tsv   --base pks_domain_for_rec_tree
```

### 7.2 NRPS
```bash
cd ./results/8_nrps
python3 "$PROJECT_ROOT/scripts/analyzing/extract_fasta_by_id.py"   nrps_for_tree.list ../1_trimed_protein/nrps_198_extracted_proteins.trim.fasta nrps_67_extracted.fasta

/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh   -i nrps_67_extracted.safe.fasta -f tsv -o nrps_67_extracted_proteins_interproscan_results.tsv   -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa

sh "$PROJECT_ROOT/src/annotation/merge_domain.sh" nrps_67_extracted_proteins_interproscan_results.tsv nrps

Rscript ./scripts/plotting/fig_domains_for_checking.R   "$PROJECT_ROOT/results/8_nrps/nrps_interproscan_results_merged.tsv"   --base nrps_67_genus --label protein

conda activate mafft
nohup mafft --thread 24 --maxiterate 1000 --localpair nrps_67_extracted.safe.fasta > nrps_67_aligned_mafft.fasta 2> mafft.log &
conda deactivate; conda activate iqtree
nohup iqtree -s nrps_67_aligned_mafft.fasta -m MFP -bb 1000 -nt 24 > iqtree_nrps.log 2>&1 &
```

**Plot**
```bash
Rscript ./scripts/plotting/fig_rec_tree.R   ./results/8_nrps/nrps_67_aligned_mafft.fasta.treefile   nrps_67_aligned_mafft.fasta   --flip_at "72;73;99;105;109;110;111;112;113;114;115;106;107"
```

**Domains for rectangular tree**
```bash
Rscript ./scripts/plotting/fig_domains_for_rec_tree.R   ./paper/paper_data/nrps_67_interproscan_results_merged.tsv   ./paper/paper_data/rec_tree/nrps_67_aligned_mafft.fasta20251002-2152_tip_order.tsv   --base nrps_domain_for_rec_tree
```
---

## 8. PKS–NRPS Crosstalk
**Network plot**
```bash
Rscript ./scripts/plotting/plot_crosstalk.R   ./results/10_pattern/nrps_tree_CA_tip_order.tsv   ./results/10_pattern/pks_tree_2KS_tip_order.tsv   crosstalk_nrps_pks

Rscript ./scripts/plotting/plot_crosstalk.R   ./results/10_pattern/nrps_tree_CA_tip_order.tsv   ./results/10_pattern/pks_tree_2KS_tip_order.tsv   crosstalk_nrps_pks --pie_by=lifestyle
```

**Tree overlay**
```bash
# Generate tip mapping first:
Rscript scripts/plotting/plot_tree_crosstalk_read_number.R   ./results/10_pattern/nrps_tree_CA_tip_order.tsv   ./results/10_pattern/pks_tree_2KS_tip_order.tsv   ./results/8_nrps/nrps_67_aligned_mafft.fasta.treefile   ./results/7_pks/pks_71_aligned_mafft.fasta.treefile   crosstalk_tree   --mode=per_tip --deg_per_tip=5 --branch_scale_pks=1.2 --show_nodes=1

Rscript scripts/plotting/plot_tree_crosstalk.R   ./results/10_pattern/nrps_tree_CA_tip_order.tsv   ./results/10_pattern/pks_tree_2KS_tip_order.tsv   ./results/8_nrps/nrps_67_aligned_mafft.fasta.treefile   ./results/7_pks/pks_71_aligned_mafft.fasta.treefile   crosstalk_tree   --mode=per_tip --deg_per_tip=5 --branch_scale_pks=1.2   --flip_at_nrps='72;73;99;105;109;110;111;112;113;114;115;106;107'   --flip_at_pks='102;103;111;112;113;114;115;116;117;127;105;96;95;79;135;136;137;106'   --anno_min=3
```

---

## 9) Chemistry plots

```bash
# 9.1 CS34 extract HPLC at 260 nm
Rscript ./scripts/plotting/fig_extract_HPLC.R   Chemfig_1_hplc_CS34   ./paper/paper_data/CS34_EXTRACT_260nm.txt   "Crude Extract HPLC" "UV 260 nm" 5 20

# 9.2 UV
Rscript ./scripts/plotting/fig_plot_uv.R   Chemfig_2_nemamide_UV   ./paper/paper_data/nemA_UV.txt="Nemamide A"   ./paper/paper_data/nemC_UV.txt="Nemamide C"   ./paper/paper_data/nemE_UV.txt="Nemamide E"

# 9.3 Marfey β-Ala
Rscript ./scripts/plotting/fig_marfey_beta_ala.R   Chemfig_3_marfey_beta_ala   ./paper/paper_data/beta_ala_340.txt   ./paper/paper_data/nemE_340.txt   "Standard: β-Alanine" "Sample: Nemamide E" "EIC, [M–H]⁻, m/z = 340"

# 9.4 Marfey Asp
Rscript ./scripts/plotting/fig_marfey_asp.R   Chemfig_4_marfey_asp   ./paper/paper_data/L-Asp_384.txt   ./paper/paper_data/DL-Asp_384.txt   ./paper/paper_data/nemC_384.txt   ./paper/paper_data/nemE_384.txt   "Standard: L-Aspartic acid" "Standard: DL-Aspartic acid"   "Sample: Nemamide C" "Sample: Nemamide E"   "EIC, [M–H]⁻, m/z = 384"
```

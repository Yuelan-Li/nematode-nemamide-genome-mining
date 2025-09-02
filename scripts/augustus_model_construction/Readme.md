# Model training via Augustus

- [1. Collect gene models](#1-collect-gene-models)
- [2. Train AUGUSTUS model](#2-train-augustus-model)

## Workflow

<p align="center">
  <img src="../../docs/2_augustus_model_training.png" alt="Workflow for building the nemamide-optimized Augustus model" width="500">
</p>

**Figure:** Overview of building the nemamide-optimized Augustus model.

## 1 Collect gene models

### 1.1. Initiate training materials from 11 genomes
Combine 11 sets of `annotation.gff` / `genome.fna` / `protein.fa` / `transcript.fa`:
```bash
sh prepare_gene_files_from_11_genomes.sh
```

Generate MAKER configuration files and modify MAKER options:
```bash
sh maker_conf.sh
```

Run initiating via MAKER:
```bash
nohup mpiexec --allow-run-as-root -n 36 maker -base pan_nematode_initiating > pan_nematode_initiating.log 2>&1 &
```

Generate `augustus_training.gff` (only AED <0.3):
```bash
awk -F'\t' '
$3=="mRNA" && match($9,/_AED=([0-9.]+)/, a) && (a[1]+0) <= 0.30 {
  if (match($9,/ID=([^;]+)/, id)) print id[1]
}' pan_nematode_training_initiating.all.gff | sort -u > aed_le_0.30_ids.txt
grep -Ff aed_le_0.30_ids.txt pan_nematode_training_initiating.all.gff > augustus_training.gff
```

Generate `augustus_training.gb` for AUGUSTUS:
```bash
/home/soft/Augustus/scripts/gff2gbSmallDNA.pl augustus_training.gff ../../../genome_softmasked.fa 1000 augustus_training.gb
```

### 1.2.  append 50 nemamide homolog training GB to the set:
```bash
# gene models from 11 WormBase-ParaSite genomes:
#   /wormg/4_maker/1_training/4_combine_results/initiate_result/for_augustus/augustus_training.gb
# 50 nemamide homologs GB:
#   /wormg/4_maker/5_retraining/0_input/gb/all_training.gb

cat /wormg/4_maker/1_training/4_combine_results/initiate_result/for_augustus/augustus_training.gb     /wormg/4_maker/5_retraining/0_input/gb/all_training.gb   > /wormg/4_maker/5_retraining/4_augustus/augustus_training.gb
```

## 2. Train AUGUSTUS model

### 2.1. Create species and initial training
```bash
/home/soft/Augustus/scripts/new_species.pl --species=pan_nematode
nohup etraining --species=pan_nematode augustus_training.gb > etraining.log 2>&1 &
```

### 2.2. Prepare training/evaluation splits
```bash
cp augustus_training.gb pan_nematode.gb
ls -lh pan_nematode.gb
grep -c LOCUS pan_nematode.gb

/home/soft/Augustus/scripts/randomSplit.pl pan_nematode.gb 200
mv pan_nematode.gb.test pan_nematode.gb.evaluation
```

### 2.3. Baseline evaluation
```bash
/home/soft/Augustus/bin/augustus --species=pan_nematode pan_nematode.gb.evaluation > first_evaluate.out 2>&1
grep -A 22 Evaluation first_evaluate.out
```
```
*******      Evaluation of gene prediction     *******
---------------------------------------------\
                 | sensitivity | specificity |
---------------------------------------------|
nucleotide level |       0.864 |       0.853 |
---------------------------------------------/
```

### 2.4. Parameter optimization
```bash
/home/soft/Augustus/scripts/randomSplit.pl pan_nematode.gb 1000
nohup /home/soft/Augustus/scripts/optimize_augustus.pl   --species=pan_nematode   --kfold=24 --cpus=24 --rounds=5   --onlytrain=pan_nematode.gb.train   pan_nematode.gb.test > opt.log 2>&1 &
```

### 2.5. Post-optimization evaluation
```bash
augustus --species=pan_nematode pan_nematode.gb.evaluation > second_evaluate.out 2>&1
grep -A 22 Evaluation second_evaluate.out
grep "nucleotide level" second_evaluate.out
```

```
*******      Evaluation of gene prediction     *******
---------------------------------------------\
                 | sensitivity | specificity |
---------------------------------------------|
nucleotide level |       0.859 |       0.902 |
---------------------------------------------/
```

### 2.6. Performance comparison

| Evaluation round                 | Sensitivity | Specificity |
|----------------------------------|-------------|-------------|
| First evaluation                 | 0.864   | **0.853**      |
| Second evaluation (optimized)    | 0.859       | **0.902**   |

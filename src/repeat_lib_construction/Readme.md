# Repeat library construction

## 1. Build the database
```bash
nohup sh 0_BuildDatabase.sh > 0_BuildDatabase.log 2>&1 & 
```

## 2. Run RepeatModeler to generate nematode-specific repeats
```bash
nohup sh 1_run_repeatmodel.sh > 1_run_repeatmodel.log 2>&1 & 
```
## 3. Download the Dfam library and merge with nematode-specific repeats
```bash
mkdir -p all_consensi
wget https://www.dfam.org/releases/Dfam_3.8/families/Dfam-RepeatMasker.lib.gz
gunzip -f Dfam-RepeatMasker.lib.gz 
# collect species-specific consensi
cat ./*/consensi.fa > nematode_repeat.fa
# merge with Dfam library
cat nematode_repeat.fa Dfam-RepeatMasker.lib > combined_dfam_nematode.fa
```

## 4. Cluster sequences to remove redundancy
```bash
/home/soft/repeat-annotation/cd-hit-v4.8.1-2019-0228/cd-hit-est   -i combined_dfam_nematode.fa   -o combined_dfam_nematode.lib   -c 0.9 -n 10 
```
#!/bin/bash
code_dir="$(cd "$(dirname "$0")" && pwd)"
. ${code_dir}/common.sh

task_id="$1"
genome_name="$2"
dir_home=${TASK_DIR}

result=""
maker_result=${task_id}_${genome_name}_"maker_result.tsv"


########################################################basic information#################################################################################################
###########################################################genome_stats.sh#########################################################################################

GENOME="${genome_name}"
FASTA_PATH="${FNA_DIR}/${genome_name}.fna"
OUTPUT="genome_basic_stats.tsv"
> "$OUTPUT" #清空文件 
# 输出表头
printf "Genome\tContigs\tTotalLength(bp)\tGC(%%)\tN50\tL50\tMaxContig\tMinContig\tAvgContig\n" >> "$OUTPUT"

# 检查文件存在性
if [ ! -f "$FASTA_PATH" ]; then
    echo "[!] FASTA file not found: $FASTA_PATH"
    exit 1
fi

echo "[*] Processing $GENOME ..."

# 生成 contig 长度文件
awk '
    /^>/ { if (seq) print length(seq); seq=""; next }
    { seq = seq $0 }
    END { if (seq) print length(seq) }
' "$FASTA_PATH" > lengths.tmp

# 统计 contigs 数量与总长度
CONTIGS=0
TOTAL=0
while read -r len; do
    CONTIGS=$((CONTIGS + 1))
    TOTAL=$((TOTAL + len))
done < lengths.tmp

# GC content
GC_COUNT=$(grep -v "^>" "$FASTA_PATH" | tr -d '\n' | grep -o -i "[GC]" | wc -l)
GC=$(awk -v gc="$GC_COUNT" -v total="$TOTAL" 'BEGIN {printf "%.2f", gc*100/total}')

# 排序 contig 长度（降序）
sort -nr lengths.tmp > lengths_sorted.tmp

# 获取 Max 和 Min
MAX=$(head -n 1 lengths_sorted.tmp)
MIN=$(tail -n 1 lengths_sorted.tmp)

# 平均长度
AVG=$(awk -v total="$TOTAL" -v n="$CONTIGS" 'BEGIN {printf "%.0f", total/n}')

# 计算 N50 和 L50
sum=0
N50=0
L50=0
i=0
while read -r len; do
    sum=$((sum + len))
    i=$((i + 1))
    if [ "$sum" -ge $((TOTAL / 2)) ]; then
        N50=$len
        L50=$i
        break
    fi
done < lengths_sorted.tmp

# 写入结果
printf "%s\t%d\t%d\t%.2f\t%d\t%d\t%d\t%d\t%d\n" "$GENOME" "$CONTIGS" "$TOTAL" "$GC" "$N50" "$L50" "$MAX" "$MIN" "$AVG" >> "$OUTPUT"

echo "[✓] Genome statistics appended to $OUTPUT"

# 清理临时文件
rm -f ./lengths.tmp ./lengths_sorted.tmp
#######################################################busco assembly#############################################################################################
cd ../busco
echo "busco assembly score"



busco_score=`grep "C:" ./busco_assembly/short_summary.specific.nematoda_odb10.busco_assembly.txt`
if [ -z "$busco_score" ]; then
    conda activate busco > /dev/null 2>&1
    busco -i ${SOFTMASKED_DIR}/${genome_name}/${genome_name}.fna.masked -l ${BUSCO_LIB} -o busco_assembly -f -m genome -c 24 > /dev/null 2>&1
    conda deactivate > /dev/null 2>&1
fi
busco_score_assembly=$(echo "$(grep "C:" ./busco_assembly/short_summary.specific.nematoda_odb10.busco_assembly.txt | head -n 1)" | sed 's/^[[:space:]]*|*//; s/|*[[:space:]]*$//')
cd ../result
#TODO Busco_score_assembly  OUTPUT文件的tsv 追加最后一列
sed -i '1s/$/\tBusco_score_assembly/' "$OUTPUT"
sed -i "2s/\$/\t$busco_score_assembly/" "$OUTPUT"

#######################################################deal maker result #############################################################################################
c9_result=`grep ${genome_name} ${GENOME_NAME_MAP} |awk -F '\t' '{print $2, $3, $4}'`
c9_result_1=$(echo "$c9_result" | cut -d ' ' -f1)
c9_result_2=$(echo "$c9_result" | cut -d ' ' -f2)
c9_result_3=$(echo "$busco_score_assembly" | awk -F'C:|\\[' '{print $2}')

echo "generate .gff and ./fasta files"
gff3_merge_file="${genome_name}.all.maker.proteins.fasta"
if [ ! -f "$gff3_merge_file" ]; then
    maker_index_log=''
    if [ -d "/wormg/4_maker/6_annotation/2_maker/${genome_name}" ]; then
        maker_index_log=/wormg/4_maker/6_annotation/2_maker/${genome_name}/${genome_name}.maker.output/${genome_name}_master_datastore_index.log
    else
        maker_index_log=${TASK_DIR}/${task_id}/${genome_name}/maker/${genome_name}.maker.output/${genome_name}_master_datastore_index.log
    fi
    $gff3_merge -d ${maker_index_log}
    $fasta_merge -d ${maker_index_log}
fi

c2_result=$(grep -c ">" ${genome_name}.all.maker.proteins.fasta)
echo "protein num=${c2_result}"
echo "CDS num=$(grep -c '>' ${genome_name}.all.maker.transcripts.fasta)"

cd ../busco
echo "running busco for transcriptome"
conda activate busco > /dev/null 2>&1
if [ ! -f ./busco_transcriptome/short_summary.specific.nematoda_odb10.busco_transcriptome.txt ]; then
    rm -rf busco_transcriptome
    busco -i ../result/${genome_name}.all.maker.transcripts.fasta -l ${BUSCO_LIB} -m transcriptome -o busco_transcriptome -f -c 24 > /dev/null 2>&1
fi
c4_result=$(grep "C:" ./busco_transcriptome/short_summary.specific.nematoda_odb10.busco_transcriptome.txt)
c4_result=$(echo "$c4_result" | tr -d '[:space:]')
echo "busco transcriptome score:${c4_result}"

echo "running busco for protein"
if [ ! -f ./busco_protein/short_summary.specific.nematoda_odb10.busco_protein.txt ]; then
    rm -rf busco_protein
    busco -i ../result/${genome_name}.all.maker.proteins.fasta -l ${BUSCO_LIB} -m protein -o busco_protein -f -c 24 > /dev/null 2>&1
fi
c5_result=$(grep "C:" ./busco_protein/short_summary.specific.nematoda_odb10.busco_protein.txt)
c5_result=$(echo "$c5_result" | tr -d '[:space:]')
echo "busco protein score:${c5_result}"
conda deactivate > /dev/null 2>&1

####################################################################################################################################################
########### extract hits
    cd ../result
    echo "running hmmsearch"
    [ ! -f nrps_hits.tbl ] && hmmsearch --tblout nrps_hits.tbl ${NRPS_MODEL} ${genome_name}.all.maker.proteins.fasta > /dev/null 2>&1

    mkdir -p nrps
    cd nrps
    awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../nrps_hits.tbl > nrps_hits_filtered.txt
    cut -d' ' -f1 nrps_hits_filtered.txt > nrps_matched_protein_ids.txt
    c7_result=$(paste -sd ';' nrps_matched_protein_ids.txt)
    echo "c7_result=${c7_result}"
    
    #plot a overview of nrps in the whole genomes
    mkdir -p overview
    cd overview
    cut -d' ' -f1  ../../nrps_hits.tbl | grep -v "#" > ${genome_name}_nrps_matched_protein_ids.txt #这个筛选条件后面可能要修改
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' ${genome_name}_nrps_matched_protein_ids.txt ../../${genome_name}.all.maker.proteins.fasta > ${genome_name}_nrps_hits_filtered_proteins.fasta
    [ ! -f ./${genome_name}_nrps_interproscan_results.tsv ] && $interproscan -i ./${genome_name}_nrps_hits_filtered_proteins.fasta -f tsv -o ./${genome_name}_nrps_interproscan_results.tsv -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa
    sh ${code_dir}/merge_domain.sh  "${genome_name}_nrps_interproscan_results.tsv" "${genome_name}_nrps"   #生成文件 *_interproscan_results_merged.stripped.tsv
    HOME=/home/lyl R_LIBS_USER=/home/lyl/R/x86_64-pc-linux-gnu-library/4.4 Rscript $plot_interpro_domains ${genome_name}_nrps_interproscan_results_merged.stripped.tsv ${genome_name}_nrps_domain_plot_all.svg "${c9_result_1}"
    cd ../../
    if [ -z "$c7_result" ]; then
        mv nrps_hits.tbl nrps_hits_maker.tbl
        hmmsearch --tblout nrps_hits.tbl ${NRPS_MODEL} ${genome_name}.all.maker.augustus.proteins.fasta > /dev/null 2>&1
        cd nrps
        awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../nrps_hits.tbl > nrps_hits_filtered.txt
        cut -d' ' -f1 nrps_hits_filtered.txt > nrps_matched_protein_ids.txt
        c7_result=$(paste -sd ';' nrps_matched_protein_ids.txt)
        echo "c7_result=${c7_result}"
        cd ../
    fi
    if [ -z "$c7_result" ]; then
        mv nrps_hits.tbl nrps_hits_augustus.tbl
        hmmsearch --tblout nrps_hits.tbl ${NRPS_MODEL} ${genome_name}.all.maker.genemark.proteins.fasta > /dev/null 2>&1
        cd nrps
        awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../nrps_hits.tbl > nrps_hits_filtered.txt
        cut -d' ' -f1 nrps_hits_filtered.txt > nrps_matched_protein_ids.txt
        c7_result=$(paste -sd ';' nrps_matched_protein_ids.txt)
        echo "c7_result=${c7_result}"
        cd ../
    fi


    [ ! -f pks_hits.tbl ] && hmmsearch --tblout pks_hits.tbl ${PKS_MODEL} ${genome_name}.all.maker.proteins.fasta > /dev/null 2>&1
    mkdir -p pks
    cd pks
    awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../pks_hits.tbl > pks_hits_filtered.txt
    cut -d' ' -f1 pks_hits_filtered.txt > pks_matched_protein_ids.txt
    c6_result=$(paste -sd ';' pks_matched_protein_ids.txt)
    echo "c6_result=${c6_result}"
    #plot a overview of pks in the whole genomes
    mkdir -p overview
    cd overview
    cut -d' ' -f1  ../../pks_hits.tbl | grep -v "#" > ${genome_name}_pks_matched_protein_ids.txt #这个筛选条件后面可能要修改
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' ${genome_name}_pks_matched_protein_ids.txt ../../${genome_name}.all.maker.proteins.fasta > ${genome_name}_pks_hits_filtered_proteins.fasta
    [ ! -f ./${genome_name}_pks_interproscan_results.tsv ] && $interproscan -i ./${genome_name}_pks_hits_filtered_proteins.fasta -f tsv -o ./${genome_name}_pks_interproscan_results.tsv -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa
    sh ${code_dir}/merge_domain.sh  "${genome_name}_pks_interproscan_results.tsv" "${genome_name}_pks" #生成文件 *_interproscan_results_merged.stripped.tsv
    HOME=/home/lyl R_LIBS_USER=/home/lyl/R/x86_64-pc-linux-gnu-library/4.4 Rscript $plot_interpro_domains ${genome_name}_pks_interproscan_results_merged.stripped.tsv ${genome_name}_pks_domain_plot_all.svg "${c9_result_1}"
    cd ../../
    if [ -z "$c6_result" ]; then
        mv pks_hits.tbl pks_hits_maker.tbl
        hmmsearch --tblout pks_hits.tbl ${PKS_MODEL} ${genome_name}.all.maker.augustus.proteins.fasta > /dev/null 2>&1
        cd pks
        awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../pks_hits.tbl > pks_hits_filtered.txt
        cut -d' ' -f1 pks_hits_filtered.txt > pks_matched_protein_ids.txt
        c6_result=$(paste -sd ';' pks_matched_protein_ids.txt)
        echo "c6_result=${c6_result}"
        cd ../
    fi
    if [ -z "$c6_result" ]; then
        mv pks_hits.tbl pks_hits_augustus.tbl
        hmmsearch --tblout pks_hits.tbl ${PKS_MODEL} ${genome_name}.all.maker.genemark.proteins.fasta > /dev/null 2>&1
        cd pks
        awk '$5==0 {if(min=="" || $8<min){min=$8; line=$0}} END{print line}' ../pks_hits.tbl > pks_hits_filtered.txt
        cut -d' ' -f1 pks_hits_filtered.txt > pks_matched_protein_ids.txt
        c6_result=$(paste -sd ';' pks_matched_protein_ids.txt)
        echo "c6_result=${c6_result}"
        cd ../
    fi

########### nrps
    cd nrps 
    > nrps_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' nrps_matched_protein_ids.txt ../${genome_name}.all.maker.proteins.fasta >> nrps_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' nrps_matched_protein_ids.txt ../${genome_name}.all.maker.augustus.proteins.fasta >> nrps_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' nrps_matched_protein_ids.txt ../${genome_name}.all.maker.genemark.proteins.fasta >> nrps_hits_filtered_proteins.fasta
    
    ## plot nrps hits
    [ -n "$c7_result" ] && [ ! -f nrps_interproscan_results.tsv ] && $interproscan -i ./nrps_hits_filtered_proteins.fasta -f tsv -o nrps_interproscan_results.tsv -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa
    sh ${code_dir}/merge_domain.sh  "nrps_interproscan_results.tsv" "nrps" #生成文件 *_interproscan_results_merged.stripped.tsv
    HOME=/home/lyl R_LIBS_USER=/home/lyl/R/x86_64-pc-linux-gnu-library/4.4 Rscript $plot_interpro_domains nrps_interproscan_results_merged.stripped.tsv  nrps_domain_plot.svg "${c9_result_1}"
    cd ../
########### pks
    cd pks
    > pks_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' pks_matched_protein_ids.txt ../${genome_name}.all.maker.proteins.fasta >> pks_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' pks_matched_protein_ids.txt ../${genome_name}.all.maker.augustus.proteins.fasta >> pks_hits_filtered_proteins.fasta
    awk 'NR==FNR{a[$1]=1; next} /^>/ {f=0; id=substr($1,2); if(id in a) f=1} f' pks_matched_protein_ids.txt ../${genome_name}.all.maker.genemark.proteins.fasta >> pks_hits_filtered_proteins.fasta

    [ -n "$c6_result" ] && [ ! -f pks_interproscan_results.tsv ] && $interproscan -i ./pks_hits_filtered_proteins.fasta -f tsv -o pks_interproscan_results.tsv -cpu 24 -appl Pfam,ProSiteProfiles,ProSitePatterns,TIGRFAM,CDD,Gene3D,SUPERFAMILY -goterms -iprlookup -pa
    sh ${code_dir}/merge_domain.sh  "pks_interproscan_results.tsv" "pks"   #生成文件 *_interproscan_results_merged.stripped.tsv
    HOME=/home/lyl R_LIBS_USER=/home/lyl/R/x86_64-pc-linux-gnu-library/4.4 Rscript $plot_interpro_domains pks_interproscan_results_merged.stripped.tsv  pks_domain_plot.svg "${c9_result_1}"
    cd ../



########### summary and update dictionary

result="${genome_name}|${c2_result}|${c4_result}|${c5_result}|${c6_result}|${c7_result}|${c9_result_1}|${c9_result_2}|${c9_result_3}"
printf "%b\n" "${result}" > ${maker_result} #每个基因组自己生成一个maker_result.tsv


cat ${maker_result} | while read line; do
    c5=$(echo $line | cut -d'|' -f5)
    c6=$(echo $line | cut -d'|' -f6)
    c7=$(echo $line | cut -d'|' -f7)
    c8=$(echo $line | cut -d'|' -f8)
    for field in "$c5" "$c6"; do
        trimmed=$(echo "$field" | xargs)
        if [ -n "$trimmed" ]; then
            OLD_IFS="$IFS"
            IFS=';'
            for item in $trimmed; do
                line="$(printf '%s\t%s' "$item" "$c7")"
                if ! grep -Fq "$line" "$proteinID2species"; then
                    echo "$line" >> "$proteinID2species"
                fi
                line="$(printf '%s\t%s' "$item" "$c8")"
                if ! grep -Fq "$line" "$proteinID2genus"; then
                    echo "$line" >> "$proteinID2genus"
                fi
            done
            IFS="$OLD_IFS"
        fi
    done
done

############plot gene structure
    mkdir -p gene_structure
    cd gene_structure
    if [ -n "$c6_result" ]; then
        python $extract_and_plot_gene_domain ${c6_result} ../pks/pks_interproscan_results_merged.stripped.tsv ../${genome_name}.all.gff ../${genome_name}.all.maker.proteins.fasta pks_${c6_result}_gene_domain.png
    fi
    if [ -n "$c7_result" ]; then
        python $extract_and_plot_gene_domain ${c7_result} ../nrps/nrps_interproscan_results_merged.stripped.tsv ../${genome_name}.all.gff ../${genome_name}.all.maker.proteins.fasta nrps_${c7_result}_gene_domain.png
    fi
    cd ..

##############extract domains
mkdir -p domains_extraction
cd domains_extraction
python3 $extract_classified_A_domains --pks_tsv ../pks/pks_interproscan_results_merged.stripped.tsv --nrps_tsv ../nrps/nrps_interproscan_results_merged.stripped.tsv --pks_fasta ../pks/pks_hits_filtered_proteins.fasta --nrps_fasta ../nrps/nrps_hits_filtered_proteins.fasta --output_fasta A_domains_classified.fasta
python3 $extract_classified_C_domains --pks_tsv ../pks/pks_interproscan_results_merged.stripped.tsv --nrps_tsv ../nrps/nrps_interproscan_results_merged.stripped.tsv --pks_fasta ../pks/pks_hits_filtered_proteins.fasta --nrps_fasta ../nrps/nrps_hits_filtered_proteins.fasta --output_fasta C_domains_classified.fasta
python3 $extract_classified_KS_domains --pks_tsv ../pks/pks_interproscan_results_merged.stripped.tsv --pks_fasta ../pks/pks_hits_filtered_proteins.fasta --output_fasta KS_domains_classified.fasta

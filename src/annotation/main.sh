#!/bin/bash
#nohup sh /wormg/20250829-nemamide_project/src/annotation/main.sh "GCA_947359475.1_20250831" "GCA_947359475.1" 1 '' '' pan_nematode_v2 1000 5 2  > GCA_947359475.1。log 2>&1 &
task_id=$1  
type=$2 # 1=acc 2=fna 3=seq
acc_no=$3   #GCA_963920975.1
fna_file_path=$4    #上传的fna 文件路径
seq=$5  #提交的序列
augustus_model=$6
pred_flank=$7
evmab_augustus=$8
evmab_genemark=$9


genome_fna=''
genome_name=''
code_dir="$(cd "$(dirname "$0")" && pwd)"
main_log=''


init() {
    . ${code_dir}/common.sh
    cd ${TASK_DIR}
    #mkdir -p elite
    mkdir -p ${task_id}
    cd ${task_id}
    main_log=`pwd`/main.log
    echo "init finished `date +"%F %T"`" > ${main_log}
}

handle_acc() {
    # 找出匹配的文件数
    fna_file_count=$(find "$FNA_DIR" -maxdepth 1 -type f -name "${acc_no}*" | wc -l)
    if [ "$fna_file_count" -eq 0 ]; then
        echo "❌ 未找fna文件，准备下载"
        mkdir -p download
        cd ./download
        $datasets download genome accession ${acc_no} --filename ./${acc_no}.zip
        if [ $? -ne 0 ]; then
            echo "datasets 下载 ${acc_no} 失败"
            exit 1
        fi
        unzip "${acc_no}.zip" && rm "${acc_no}.zip"
        fna_file_count=$(find ncbi_dataset/data -name "*.fna" | wc -l)
        if [ "$fna_file_count" -eq 0 ]; then
            echo "下载结果中没有找到 .fna 文件"
            exit 1
        elif [ "$fna_file_count" -eq 1 ]; then
            echo "找到一个 .fna 文件"
            genome_fna=$(basename $(find ncbi_dataset/data -name "*.fna"))
            genome_name=${genome_fna%.fna}
            mkdir -p ../${genome_name}
            #mkdir -p ../${genome_name}/fna
            #find ncbi_dataset/data -name "*.fna" -exec cp {} ../${genome_name}/fna \;
            #cp "../${genome_name}/fna/${genome_fna}" "$FNA_DIR"
            find ncbi_dataset/data -name "*.fna" -exec cp {} "$FNA_DIR" \;
            cd ../  #回到 task_id 目录
            rm -rf ./download/md5sum.txt
            rm -rf ./download/ncbi_dataset
            rm -rf ./download/README.md
        else
            echo "找到多个 .fna 文件：$fna_file_count 个"
            exit 1
        fi
    elif [ "$fna_file_count" -eq 1 ]; then
        genome_fna=$(find "$FNA_DIR" -maxdepth 1 -type f -name "${acc_no}*" | head -n 1)
        genome_fna=$(basename "$genome_fna")
        genome_name=${genome_fna%.fna}
        #mkdir -p ./${genome_name}/fna
        #[ ! -f "./${genome_name}/fna/${genome_fna}" ] && cp "$FNA_DIR/$genome_fna" ./${genome_name}/fna
        mkdir -p ./${genome_name}
    else
        echo "❗ 多个匹配文件："
        find "$FNA_DIR" -maxdepth 1 -type f -name "${acc_no}*"
        exit 1
    fi
}
handle_fna_file() {
    genome_fna=$(basename ${fna_file_path})
    genome_name=${genome_fna%.fna}
    mkdir -p ./${genome_name}/fna
    cp ${fna_file_path} ./${genome_name}/fna
}
handle_seq() {
    rand4=$(printf "%04d" $((RANDOM % 10000)))
    genome_fna=${rand4}_seq.fna
    genome_name=${genome_fna%.fna}
    mkdir -p ./${genome_name}/fna
    echo $seq > ./${genome_name}/fna/${genome_fna}
}

init

if [ "$type" = "1" ]; then
    handle_acc
elif [ "$type" = "2" ]; then
    handle_fna_file
elif [ "$type" = "3" ]; then
    handle_seq
else
  echo "❌ error type=$type"  >> ${main_log}
  exit 1
fi
echo "get genome_name: ${genome_name}" >> ${main_log}
cd ${genome_name}
mkdir -p repeatmasker
mkdir -p genemark
mkdir -p busco
mkdir -p maker
mkdir -p logs
mkdir -p result
##### RepeatMasker #####
cd repeatmasker
if [ ! -f "./${genome_fna}.masked" ]; then
    if [ -f "${SOFTMASKED_DIR}/${genome_name}/${genome_fna}.masked" ]; then
        #cp ${SOFTMASKED_DIR}/${genome_name}/${genome_fna}.masked ./
        echo "${SOFTMASKED_DIR}/${genome_name}/${genome_fna}.masked finded"  >> ${main_log} 
    else
        $RepeatMasker -lib ${REPEAT_LIB} -dir ${SOFTMASKED_DIR}/${genome_name} ${FNA_DIR}/${genome_fna} -pa 16 -xsmall > ../logs/repeatmasker.log 2>&1
    fi
fi
cd ..
echo "repeatmasker finished" >> ${main_log}
##### genemark #####
cd genemark
if [ ! -f "./gmhmm.mod" ]; then
    if [ -f "${GENEMARK_ROOT}/${genome_name}/gmhmm.mod" ]; then
        #cp ${GENEMARK_ROOT}/${genome_name}/gmhmm.mod ./
        echo "${GENEMARK_ROOT}/${genome_name}/gmhmm.mod finded"  >> ${main_log} 
    else
        $gmes_petap --sequence  ${SOFTMASKED_DIR}/${genome_name}/${genome_fna}.masked \
        --ES \
        --work_dir ${GENEMARK_ROOT}/${genome_name} \
        --cores 30 \
        --soft_mask auto \
        > ../logs/genemark.log 2>&1
    fi
fi
cd ..
echo "genemark finished" >> ${main_log}
##### maker #####

cd maker
sh -x ${code_dir}/run_annotation.sh "${task_id}" "${genome_name}" "${augustus_model}" "${pred_flank}" "${evmab_augustus}" "${evmab_genemark}" > ../logs/maker.log 2>&1
cd ..
echo "maker finished" >> ${main_log}
#### processing #####
cd result
sh -x ${code_dir}/run_processing.sh "${task_id}" "${genome_name}" > ../logs/processing.log 2>&1
echo "processing finished" >> ${main_log}

echo "finished `date +"%F %T"`" >> ${main_log}


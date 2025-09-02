#!/bin/bash

code_dir="$(cd "$(dirname "$0")" && pwd)"
. ${code_dir}/common.sh

task_id=$1
genome_name=$2
augustus_model=$3
pred_flank=$4
evmab_augustus=$5
evmab_genemark=$6

maker_run_flag=
mpi_maker_pid=
mpi_maker_log=
cpus=
base_name=
maker_output=
master_datastore_index=
gene_num=
index_log_unfinished_count=
check_error_count=
sigterm_received_count=

get_maker_run_cpus() {
    if [ "$gene_num" -ge "$cpus" ]; then
        cpus=$((cpus + 2))
    else
        cpus=$((gene_num + 2))
    fi
    echo "The number of cpus running maker is ${cpus}"
}
judge_maker_run() {
    if [ "$check_error_count" -ge 10 ]; then
        maker_run_flag=0
        echo "HAVE to finish, genome_name=$genome_name, contig number=$gene_num, finished number=$index_log_unfinished_count"
        echo "master_datastore_index.log show all line finished!!!"
        return
    fi
    if [ "$sigterm_received_count" -ge 5 ]; then
        maker_run_flag=0
        echo "ERROR, genome_name=$genome_name, contig number=$gene_num, finished number=$index_log_unfinished_count"
        return
    fi
    if [ -d "$maker_output" ]; then
        if [ -e "$maker_output/$master_datastore_index" ]; then
            index_log_unfinished_count=`grep "FINISHED" "${maker_output}/${master_datastore_index}" | sort | uniq | wc -l`
            # genomic_softmasked_master_datastore_index.log 存在不是 FINISHED 的行
            if [ "$index_log_unfinished_count" -ne "$gene_num" ]; then
                maker_run_flag=1
            else
                maker_run_flag=0
                echo "FINISHED normally, genome_name=$genome_name, contig number=$gene_num, finished number=$index_log_unfinished_count" 
                echo "master_datastore_index.log show all line finished!!!"
            fi
        else
            maker_run_flag=1
        fi
    else
        maker_run_flag=1
    fi

    if [ "$maker_run_flag" -eq 1 ]; then
        nohup mpiexec --allow-run-as-root -n ${cpus} maker -base ${base_name} -fix_nucleotides >> ${mpi_maker_log} 2>&1 &
        mpi_maker_pid=$!
        echo "maker run mpi_maker_pid=${mpi_maker_pid}"
    fi
}
check_maker_log() {
    error_msg=`tail -n 20 ${mpi_maker_log} |grep "SIGTERM received"`
    echo "check_maker_log error msg: ${error_msg}"
    if [ -z "$error_msg" ]; then
        check_error_count=$((check_error_count + 1))
    else
        sigterm_received_count=$((sigterm_received_count + 1))
    fi 
}


run_maker() {
    check_error_count=0
    sigterm_received_count=0
    if [ -d "/wormg/4_maker/6_annotation/2_maker/${genome_name}" ]; then
        cd /wormg/4_maker/6_annotation/2_maker/${genome_name}
    else
        cd ${TASK_DIR}/${task_id}/${genome_name}
        mkdir -p maker
        cd maker
    fi

    
    $maker -CTL

    genome="genome=${SOFTMASKED_DIR}/${genome_name}/${genome_name}.fna.masked"
    model_org="model_org="
    repeat_protein="repeat_protein="
    pred_flank="pred_flank=${pred_flank}" #1000
    gmhmm="gmhmm=${GENEMARK_ROOT}/${genome_name}/gmhmm.mod" #GeneMark HMM file
    augustus_species="augustus_species=${augustus_model}"    #"augustus_species=pan_nematode_v2" #Augustus gene prediction species model
    run_evm="run_evm=1" #run EvidenceModeler, 1 = yes, 0 = no
    min_protein="min_protein=50"
    keep_preds="keep_preds=1"

    sed -i "s|^genome=.*$|${genome}|g" maker_opts.ctl
    sed -i "s|^model_org=.*$|${model_org}|g" maker_opts.ctl
    sed -i "s|^repeat_protein=.*$|${repeat_protein}|g" maker_opts.ctl
    sed -i "s|^pred_flank=.*$|${pred_flank}|g" maker_opts.ctl
    sed -i "s|^gmhmm=.*$|${gmhmm}|g" maker_opts.ctl
    sed -i "s|^augustus_species=.*$|${augustus_species}|g" maker_opts.ctl
    sed -i "s|^run_evm=.*$|${run_evm}|g" maker_opts.ctl
    sed -i "s|^min_protein=.*$|${min_protein}|g" maker_opts.ctl
    sed -i "s|^keep_preds=.*$|${keep_preds}|g" maker_opts.ctl

    evmab_augustus="evmab:augustus=${evmab_augustus}" #weight for augustus sourced predictions
    evmab_genemark="evmab:genemark=${evmab_genemark}" #weight for genemark sourced predictions
    sed -i "s|^evmab:augustus=.*$|${evmab_augustus}|g" maker_evm.ctl
    sed -i "s|^evmab:genemark=.*$|${evmab_genemark}|g" maker_evm.ctl

    
    gmhmme3="gmhmme3=$gmhmme3" #location of eukaryotic genemark executable
    evm="evm=$evm" #location of EvidenceModeler executable
    sed -i "s|^gmhmme3=.*$|${gmhmme3}|g" maker_exe.ctl
    sed -i "s|^evm=.*$|${evm}|g" maker_exe.ctl

    #------maker------
    maker_run_flag=0
    mpi_maker_pid=0
    mpi_maker_log=${genome_name}.log
    cpus=10
    base_name=${genome_name}
    maker_output=${base_name}.maker.output
    master_datastore_index=${base_name}_master_datastore_index.log
    gene_num=`grep -c ">" ${SOFTMASKED_DIR}/${genome_name}/${genome_name}.fna.masked`



    get_maker_run_cpus
    judge_maker_run

    ##监测 maker 运行情况
    mpi_ps_count=`ps -p ${mpi_maker_pid} |grep ${mpi_maker_pid} |wc -l`

    while true; do
        if [ $mpi_ps_count -eq 1 ]; then
            #echo "maker monitor run ok mpi_maker_pid=${mpi_maker_pid}"
            sleep 60
            mpi_ps_count=`ps -p ${mpi_maker_pid} |grep ${mpi_maker_pid} |wc -l`
        else ### 进程号消失
            check_maker_log
            judge_maker_run
            if [ "$maker_run_flag" -eq 0 ]; then
                break
            fi
            sleep 60
            mpi_ps_count=`ps -p ${mpi_maker_pid} |grep ${mpi_maker_pid} |wc -l`
        fi
    done
}



echo "#################$(date '+%Y-%m-%d %H:%M:%S') $line start run maker in annotation2#############"
run_maker
echo "#################$(date '+%Y-%m-%d %H:%M:%S') $line end run maker in annotation2##############"

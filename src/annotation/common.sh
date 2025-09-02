#!/bin/bash
echo "common.sh running"
#------------------------------------------------------------------------------
#fna 文件仓库,只放ncbi下载的
FNA_DIR="/wormg/0_input/ncbi_database_fna_file"
SOFTMASKED_DIR="/wormg/2_repeatmasker/softmasked_fna"
GENEMARK_ROOT="/wormg/4_maker/6_annotation/1_genemark"
#------------------------------------------------------------------------------
# 任务工作目录
TASK_DIR="/wormg/20250829-nemamide_project/data"
#文件
REPEAT_LIB="/wormg/20250829-nemamide_project/resources/repeat_lib/combined_dfam_nematode.lib"
BUSCO_LIB="/wormg/20250829-nemamide_project/resources/busco_lib/nematoda_odb10"
GENOME_NAME_MAP="/wormg/20250829-nemamide_project/resources/genome_name_map.txt"
NRPS_MODEL="/wormg/20250829-nemamide_project/src/models/nrps_model.hmm"
PKS_MODEL="/wormg/20250829-nemamide_project/src/models/pks_model.hmm"
PFAMA=/wormg/20250829-nemamide_project/src/models/hmmer-3.4/Pfam-A.hmm
proteinID2species=/wormg/20250829-nemamide_project/resources/proteinID2species.txt
proteinID2genus=/wormg/20250829-nemamide_project/resources/proteinID2genus.txt
#------------------------------------------------------------------------------
# 文件服务器
file_server_user=remoteuser
file_server_host=192.168.1.100
file_server_passwd=mypassword
#------------------------------------------------------------------------------

#------------------------------------------------------------------------------
#软件
datasets=/home/soft/datasets
RepeatMasker=/home/soft/repeat-annotation/RepeatMasker/RepeatMasker
gmes_petap=/home/soft/GeneMark-ETP/bin/gmes/gmes_petap.pl
maker=/home/soft/maker-3.01.04/maker/bin/maker
gmhmme3=/home/soft/GeneMark-ETP/bin/gmes/gmhmme3
evm=/home/miniconda3/envs/evidencemodeler/bin/EvmUtils/evidence_modeler.pl
gff3_merge=/home/soft/maker-3.01.04/maker/bin/gff3_merge
fasta_merge=/home/soft/maker-3.01.04/maker/bin/fasta_merge
interproscan=/home/soft/interproscan/interproscan-5.72-103.0/interproscan.sh

export PATH=$PATH:/home/soft/hmmer-3.4/bin
. /home/miniconda3/bin/activate > /dev/null 2>&1
#------------------------------------------------------------------------------
#其他脚本
corrected_interpro_domains=/wormg/20250829-nemamide_project/src/annotation/corrected_interpro_domains.py
merge_interpro_domains=/wormg/20250829-nemamide_project/src/annotation/merged_interpro_domains.py
strip_interpro_file=/wormg/20250829-nemamide_project/src/annotation/strip_merged_for_plot.py
plot_interpro_domains=/wormg/20250829-nemamide_project/src/annotation/plot_interpro_domains_1_species.R
extract_and_plot_gene_domain=/wormg/20250829-nemamide_project/src/annotation/extract_and_plot_gene_domain.py
extract_classified_A_domains=/wormg/20250829-nemamide_project/src/annotation/extract_classified_A_domains.py
extract_classified_C_domains=/wormg/20250829-nemamide_project/src/annotation/extract_classified_C_domains.py
extract_classified_KS_domains=/wormg/20250829-nemamide_project/src/annotation/extract_classified_KS_domains.py

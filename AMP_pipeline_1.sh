#!/bin/bash


CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"

AMP_dir=/home/wangxia/hudi/AMP
data_dir=${AMP_dir}/00_all_data/ncbi_fna
CPU_nums=16
result_dir=/home/wangxia/hudi/AMP/result




## 01_dRep

#conda create -n dRep_hudi python=3.10 -y
#conda install -c conda-forge drep -y
conda activate dRep_hudi

mkdir -p ${AMP_dir}/01_dRep

dRep dereplicate ${AMP_dir}/01_dRep \
  -g ${data_dir}/*.fna \
  -p ${CPU_nums} \
  --S_algorithm fastANI \
  -pa 0.9 \
  -sa 0.95

conda deactivate 


## 02_GTDBTK
conda activate gtdbtk_hd
mkdir -p ${AMP_dir}/02_GTDBTK_result

# 02.1_GTDBTK
mkdir -p ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result
export GTDBTK_DATA_PATH=/home/wangxia/hudi/software/gtdbtk_db/release220
gtdbtk classify_wf \
  --genome_dir ${AMP_dir}/01_dRep/dereplicated_genomes \
  --out_dir ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result \
  --extension fna \
  --cpus ${CPU_nums} \
  --skip_ani_screen

# 02.2_BMGE
gunzip ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/gtdbtk.bac120.user_msa.fasta.gz
java -jar /home/wangxia/hudi/software/BMGE/src/BMGE.jar \
  -i ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/gtdbtk.bac120.user_msa.fasta \
  -t AA \
  -o ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/bac120_trimmed.aln

# 02.3_FastTree
FastTree \
  -lg -gamma ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/bac120_trimmed.aln > ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/bac120.tree.nwk

mv ${AMP_dir}/02_GTDBTK_result/02.1_GTDBTK_result/align/bac120.tree.nwk ${result_dir}

conda deactivate 



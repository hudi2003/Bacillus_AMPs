#!/bin/bash

CONDA_BASE=$(conda info --base)
source "$CONDA_BASE/etc/profile.d/conda.sh"

AMP_dir=/home/wangxia/hudi/AMP
# genome_dir=${AMP_dir}/01_dRep/dereplicated_genomes
genome_dir=/home/wangxia/hudi/AMP/00_all_data/ncbi_fna
CPU_nums=16
result_dir=/home/wangxia/hudi/AMP/result

## 03_Macrel

conda activate macrel_hudi

mkdir -p ${result_dir}/macrel_result
mkdir -p ${AMP_dir}/03_macrel

for genome in ${genome_dir}/*.fna; do
    basename=$(basename "${genome}" .fna)
    macrel contigs \
      --fasta "${genome}" \
      --output "${AMP_dir}/03_macrel/all_genome/${basename}" \
      --threads 32
    
    gunzip ${AMP_dir}/03_macrel/all_genome/${basename}/macrel.out.prediction.gz
    gunzip ${AMP_dir}/03_macrel/all_genome/${basename}/macrel.out.percontigs.gz
done

# conda deactivate

bash /home/wangxia/hudi/AMP/get_AMP_sequences.sh

mv /home/wangxia/hudi/AMP/03_macrel/all_genome/all_sequences.faa /home/wangxia/hudi/AMP/04_cd-hit

# 04_cd-hit

mkdir -p ${AMP_dir}/04_cd-hit

cd-hit -i /home/wangxia/hudi/AMP/04_cd-hit/all_sequences.faa \
       -o ${AMP_dir}/04_cd-hit/all_amp_cdhit100.faa \
       -c 1.0 \
       -aS 1.0 \
       -aL 1.0 \
       -G 0 \
       -M 16000 \
       -T ${CPU_nums}

cp ${AMP_dir}/04_cd-hit/all_smorfs_amp_cdhit100.faa ${result_dir}

# 05_DIAMOND
# 查询序列文件
QUERY="/home/wangxia/hudi/AMP/04_cd-hit/all_amp_cdhit100.faa"
# 数据库路径
DB_DIR="/home/wangxia/hudi/software/diamond_database"
# 输出目录
OUTDIR="${AMP_dir}/05_diamond"
mkdir -p $OUTDIR
# 数据库列表
DBS=("ADP_db.dmnd" "AMPSphere_db.dmnd" "dbAMP3_db.dmnd")  # 如有第四个请补充

# DIAMOND比对
for DB in "${DBS[@]}"; do
    BASENAME=$(basename $DB .dmnd)
    diamond blastp \
        -q "$QUERY" \
        -d "$DB_DIR/$DB" \
        -o "$OUTDIR/${BASENAME}_match.tsv" \
        --id 100 \
        --query-cover 100 \
        --subject-cover 100 \
        --very-sensitive \
        -k 1 \
        -e 1e-5 \
        -f 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore \
        --threads 16
done

cut -f1 /home/wangxia/hudi/AMP/05_diamond/AMPSphere_db_match.tsv | sort | uniq > matched_ids.txt
seqkit grep -v -f matched_ids.txt /home/wangxia/hudi/AMP/05_diamond/all_amp_cdhit100.faa > unmatched_amp.faa
grep -v "^>" unmatched_amp.faa > unmatched_amp.txt


# ## 06_Biopython

mkdir -p ${AMP_dir}/06_biopython
python ${AMP_dir}/biopython.py
cut -d',' -f2 /home/wangxia/hudi/AMP/06_biopython/peptide_properties.csv | tail -n +2 > /home/wangxia/hudi/AMP/06_biopython/AMP_APEX_input_sequences.txt

# 07_APEX

conda activate apex_hudi
mkdir -p ${AMP_dir}/07_apex
cd /home/wangxia/hudi/software/apex
python predict.py
mv /home/wangxia/hudi/software/apex/Predicted_MICs.csv /home/wangxia/hudi/AMP/07_apex
conda deactivate

python /home/wangxia/hudi/AMP/mic100.py
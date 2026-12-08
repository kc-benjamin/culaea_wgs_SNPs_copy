#!/bin/bash

#SBATCH --partition=batch 
#SBATCH --job-name="download_files"
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=100G
#SBATCH --time=0-24:00:00
#SBATCH --mail-user=kcb95328@uga.edu
#SBATCH --mail-type=ALL
#SBATCH --output=98_log_files/file_download_%j.out
#SBATCH --array=1-97

ml SRA-Toolkit/3.2.0-gompi-2024a
cd $SLURM_SUBMIT_DIR

POP="/home/kcb95328/Info-Muir"
LIST="SRR_Acc_List_ML.txt"
OUTDIR="/scratch/kcb95328/MuirLakeBrooks/04_raw_data"

sample_name=$(cut -f1 ${POP}/${LIST} | sed -n "${SLURM_ARRAY_TASK_ID}p")

prefetch ${sample_name} -O ${OUTDIR}

fasterq-dump ${OUTDIR}/${sample_name} --outdir ${OUTDIR} --threads 8

gzip ${OUTDIR}/${sample_name}.fastq

# Astotin Lake: PRJNA895038
# Shunda Lake: PRJNA838194
# Muir Lake: PRJNA838068
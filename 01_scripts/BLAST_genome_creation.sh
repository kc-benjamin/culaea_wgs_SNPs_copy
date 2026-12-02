#!/bin/bash
#SBATCH --partition=batch
#SBATCH --job-name="blast_db_create"
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --time=012:00:00
#SBATCH --mem=600G
#SBATCH --mail-user=kcb95328@uga.edu
#SBATCH --mail-type=ALL
#SBATCH --output=blast_db_create_%j.out
#SBATCH --error=blast_db_create_%j.err

cd $SLURM_SUBMIT_DIR

makeblastdb -in /home/kcb95328/genomes/stickleback_v5_assembly.fa -parse_seqids -blastdb_version 5 \
    -title "Threespine Reference - UGA" -dbtype nucl -out threespine_ref_db
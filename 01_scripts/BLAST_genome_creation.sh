#!/bin/bash
#SBATCH --partition=highmem_p
#SBATCH --job-name="blast_db_tblast"
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=7-00:00:00
#SBATCH --mem=600G
#SBATCH --mail-user=kcb95328@uga.edu
#SBATCH --mail-type=ALL
#SBATCH --output=99_log_files/blast_db_tblast_%j.out
#SBATCH --error=99_log_files/blast_db_tblast_%j.err

cd $SLURM_SUBMIT_DIR
ml BLAST+/2.17.0-gompi-2026.1

#variables
CHROMS="/home/kcb95328/genomes/individual-chrs"

#makeblastdb -in /home/kcb95328/genomes/stickleback_v5_assembly.fa -blastdb_version 5 \
#     -title "stickleback_v5_assembly" -dbtype nucl -out threespine_ref_nucl_db

#generates the brook genome alignment in protein sequence annotation (as well as the genome)
for chr in "$CHROMS"/*; do
    [[ -f "$chr" ]] || continue
    chr_name=${chr##*/}
    echo "Running tblastx for $chr"
    tblastx -query "$chr" -db threespine_ref_nucl_db -max_target_seqs 5 \
    -out $SLURM_SUBMIT_DIR/T-B_${chr_name%.*}_prot_align.blast
done

#tblastx -query /home/kcb95328/genomes/GCF_949316345.1_Punpun_genome.fa -db threespine_ref_nucl_db -max_target_seqs 5 -out T-N_prot_align.blast


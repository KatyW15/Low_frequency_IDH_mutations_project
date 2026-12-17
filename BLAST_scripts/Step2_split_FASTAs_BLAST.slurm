#!/bin/bash

#SBATCH --job-name=BLAST_parallel
#SBATCH --output=slurm_out/BLAST_Step2_%J.out
#SBATCH --error=slurm_out/BLAST_Step2_%J.err
#SBATCH --partition=amilan
#SBATCH --qos=normal
#SBATCH --account=amc-general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=05:00:00
#SBATCH --mail-type=FAIL,END                            # Send an email when the job begins and when it ends running [BEGIN,FAIL,END]
#SBATCH --array=1-15



###
# usage:
# sbatch Step2_split_FASTAs_BLAST.slurm $WORK_DIR
# $1 = work dir (one for each set of samples)
###



set -euo pipefail

# Making sure to send the caches to /scratch so that we do not fill $HOME and /tmp
export TMP=/scratch/alpine/$USER/cache_dir
mkdir -pv $TMP
export TEMP=$TMP
export TMPDIR=$TMP
export TEMPDIR=$TMP
export PIP_CACHE_DIR=$TMP


###############################################
# RUN THIS ONCE BEFORE RUNNING THIS FILE!!
###############################################
# PRE: build BLAST DB
###############################################
#conda activate BLAST_env
#makeblastdb -in "/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/IDH1_three_mutants_w_controls.fasta" -dbtype nucl -parse_seqids -out /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/ref_db
#makeblastdb -in "/projects/$USER/IDH_low_frequency_mut/BLAST_scripts/IDH1_three_mutants_w_controls.fasta" -dbtype nucl -parse_seqids -out /projects/$USER/IDH_low_frequency_mut/BLAST_scripts/ref_db

###############################################
# make file with all combined fasta files
###############################################
## !! FASTA files must be in same wd or update 
#ls /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/FASTAs/*.fasta  > /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/Step2_list_of_fasta_files.txt
#ls /scratch/alpine/$USER/IDH_mut_BLAST/BLAST_wd_additional_admira_20260505/FASTAs/*.fasta > /scratch/alpine/$USER/IDH_mut_BLAST/BLAST_wd_additional_admira_20260505/Step2_list_of_fasta_files.txt

############################################### END





###############################################
# Load environment
###############################################
module purge
module load miniforge
module load gnu_parallel
conda activate BLAST_env

###############################################
# Set up variables
###############################################
WORK_DIR=$1
OUT_DIR="$WORK_DIR/filtered_BLAST_output"
SUMMARY_DIR="$WORK_DIR/summary_counts"
READCOUNT_DIR="$WORK_DIR/fasta_read_counts"

mkdir -p "$OUT_DIR" "$SUMMARY_DIR" "$READCOUNT_DIR"

cd $WORK_DIR


# Reference file (give full path)
REF="/projects/$USER/IDH_low_frequency_mut/BLAST_scripts/IDH1_three_mutants_w_controls.fasta"
# Names of reference sequences (must match FASTA headers, without the leading '>')
REFS=(
  "IDH1_WT"
  "IDH2_WT"
  "IDH1R132C"
  "IDH1R132H"
  "IDH2R172K"
  "IDH1_R132C_R132H"
  "neg_ctl_IDH1R132C_TtoG"
  "neg_ctl_IDH1R132H_AtoC"
  "neg_ctl_IDH1_1"
  "neg_ctl_IDH1_2"
  "neg_ctl_IDH1_3"
  "neg_ctl_IDH1_4"
  "neg_ctl_IDH2R172K_AtoC"
  "neg_ctl_IDH2_1"
  "neg_ctl_IDH2_2"
  "neg_ctl_IDH2_3"
  "neg_ctl_IDH2_4"
  "all_ATCG_neg_ctl"
)


###############################################
# Get sample for this array task
###############################################
line_number=$SLURM_ARRAY_TASK_ID
COMBINED_FASTA=$(ls "${WORK_DIR}"/FASTAs/*.fasta | sed -n "${line_number}p")
MIN_NAME=$(basename "$COMBINED_FASTA" | sed -E 's/_combined\.fasta$//')

echo "====================================="
echo "Processing sample: $MIN_NAME"
echo "Array ID: $SLURM_ARRAY_TASK_ID"
date
echo "====================================="

###############################################
# Count FASTA reads
###############################################
TOTAL_READS=$(grep -c '^>' "$COMBINED_FASTA")
echo "Total reads: $TOTAL_READS"

echo -e "${MIN_NAME}\t${TOTAL_READS}" > \
    "${READCOUNT_DIR}/${MIN_NAME}_fasta_readcount.tsv"

###############################################
# Run BLAST using streaming + GNU parallel
###############################################

FILTERED_OUT="${OUT_DIR}/${MIN_NAME}_filtered_all.tsv"

echo "Running BLAST with $SLURM_CPUS_PER_TASK parallel jobs..."

parallel -j $SLURM_CPUS_PER_TASK \
         --pipe \
         --recstart '>' \
         --block 20M \
'
blastn -task blastn-short \
       -query - \
       -db /projects/$USER/IDH_low_frequency_mut/BLAST_scripts/ref_db \
       -num_threads 1 \
       -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq" \
| awk '"'"'$4 >= 25 && $5 == 0'"'"'
' < "$COMBINED_FASTA" \
> "$FILTERED_OUT"

echo "BLAST complete."

###############################################
# Summary counts per reference
###############################################
awk '{counts[$2]++} END {for (seq in counts) print seq "\t" counts[seq]}' \
    "$FILTERED_OUT" \
    | sort -k2,2nr \
    > "${SUMMARY_DIR}/${MIN_NAME}_summary.tsv"

echo "Summary written."


echo "====================================="
echo "Sample $MIN_NAME COMPLETE"
date
echo "====================================="
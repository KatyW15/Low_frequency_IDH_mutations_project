#!/bin/bash

#SBATCH --job-name=BLAST_Step2                          # Job name
#SBATCH --output=/scratch/alpine/%u/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/slurm_out/BLAST_Step2_%j.out              # Job output file name
#SBATCH --error=/scratch/alpine/%u/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/slurm_out/BLAST_Step2_%j.err               # Job error file name
#SBATCH --partition=amilan                              # Main CPU partition
#SBATCH --qos=normal                                    # https://curc.readthedocs.io/en/latest/running-jobs/job-resources.html
#SBATCH --account=amc-general                           # Anschutz Medical campus account on Alpine 
#SBATCH --nodes=1                                       # Requesting only 1 node since there is no software for pipeline distribution (MPI)
#SBATCH --ntasks=1                                      # max 64 cores on a CPU partition
#SBATCH --cpus-per-task=8                               # like threads kinda, used for $SLURM_CPUS_PER_TASK
#SBATCH --time=24:00:00                                 # Job run time max
#SBATCH --mail-type=FAIL,END                            # Send an email when the job begins and when it ends running [BEGIN,FAIL,END]
#SBATCH --array=1-5                                     # Adding job arrays


#check slurm variables
echo "SLURM_JOB_ID: $SLURM_JOB_ID"
echo "SLURM_NTASKS: $SLURM_NTASKS"
echo "SLURM_CPUS_PER_TASK: $SLURM_CPUS_PER_TASK"
echo "SLURM_JOB_CPUS_PER_NODE: $SLURM_JOB_CPUS_PER_NODE"


###############################################
# RUN THIS ONCE BEFORE RUNNING THIS FILE!!
###############################################
# PRE: build BLAST DB
###############################################
#conda activate BLAST_env
#makeblastdb -in "/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/IDH1_three_mutants_w_controls.fasta" -dbtype nucl -parse_seqids -out /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/ref_db

###############################################
# make file with all combined fasta files
###############################################
## !! FASTA files must be in same wd or update 
#ls /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/FASTAs/*.fasta  > /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/Step2_list_of_fasta_files.txt

############################################### END



# Loading the modules and activate the environment:
module purge
module load miniforge
conda activate BLAST_env


# Making sure to send the caches to /scratch so that we do not fill $HOME and /tmp

export TMP=/scratch/alpine/$USER/cache_dir
mkdir -pv $TMP
export TEMP=$TMP
export TMPDIR=$TMP
export TEMPDIR=$TMP
export PIP_CACHE_DIR=$TMP

set -euo pipefail



###############################################
# SET VARIABLES
###############################################

date
# working directory 
WORK_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd"
mkdir -p $WORK_DIR
cd $WORK_DIR
echo "work dir: $WORK_DIR"

# FASTA directory
FA_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/FASTAs"
echo "FASTA dir: $FA_DIR"

# output combined FASTA directory 
OUT_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/raw_BLAST_output"
mkdir -p "$OUT_DIR"
echo "output folder: $OUT_DIR"


# Reference file (give full path)
REF="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/IDH1_three_mutants_w_controls.fasta"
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


# Getting the line number corresponding to the file
export line_number=$SLURM_ARRAY_TASK_ID #each array runs a file based on the array num
echo "array number $SLURM_ARRAY_TASK_ID"
COMBINED_FASTA=`sed -n ${line_number}p $WORK_DIR/Step2_list_of_fasta_files.txt`
MIN_NAME=$(basename "$COMBINED_FASTA" | sed -E 's/_combined\.fasta$//')
echo "SAMPLE: $MIN_NAME"


#sanity check, make sure variables are populating before continuing
[[ -z "$WORK_DIR" ]] && { echo "Error: WORK_DIR not found" >&2; exit 1; }
[[ -z "$FA_DIR" ]] && { echo "Error: FA_DIR not found" >&2; exit 1; }
[[ -z "$OUT_DIR" ]] && { echo "Error: OUT_DIR not found" >&2; exit 1; }
[[ -z "$COMBINED_FASTA" ]] && { echo "Error: COMBINED_FASTA not found" >&2; exit 1; }
[[ -z "$MIN_NAME" ]] && { echo "Error: MIN_NAME not found" >&2; exit 1; }
[[ -z "$REF" ]] && { echo "Error: REF not found" >&2; exit 1; }

#ensure all directories exsist
mkdir -p "$WORK_DIR"/filtered_results "$WORK_DIR"/summary_counts "$WORK_DIR"/fasta_read_counts "$WORK_DIR"/final_summary


###########################################
# RUN BLASTN (resumable)
###########################################
echo "starting BLAST..."
date

BLAST_OUT="${WORK_DIR}/filtered_results/${MIN_NAME}_filtered.tsv"
if [ ! -f "$BLAST_OUT" ]; then
  echo "Running blastn for $COMBINED_FASTA ..."
  #echo "nthreads= $SLURM_CPUS_PER_TASK"
  blastn -task blastn-short \
    -query "$COMBINED_FASTA" \
    -db ref_db \
    -num_threads $SLURM_CPUS_PER_TASK \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq" \
    | awk '$4 >= 25 && $5 == 0' > "${WORK_DIR}/filtered_results/${MIN_NAME}_filtered.tsv"  ######filter blast out immediately so don't write large blast out file

else
  echo "[SKIP] BLAST output exists: $BLAST_OUT"
fi

echo "$MIN_NAME BLAST DONE :)"
date


## Don't need this part since combined into one step above 
###########################################
# FILTER BLAST RESULTS (>=25 bp, 0 mismatches)
###########################################
#if [ -f "$BLAST_OUT" ]; then #if blast_out file exsists, then...
#	awk '$4 >= 25 && $5 == 0' "$BLAST_OUT" > "${WORK_DIR}/filtered_results/${MIN_NAME}_filtered.tsv"
#	echo "Filtered results written to ${FIL_DIR}/${MIN_NAME}_filtered.tsv"
#fi
#
###########################################
# CLEAN UP BLAST_OUT
###########################################
#rm $BLAST_OUT


echo "starting data processing..."


###########################################
# COUNT FASTA READS
###########################################
FASTA_READS=$(grep -c '^>' "$COMBINED_FASTA" || true)
echo -e "${MIN_NAME}\t${FASTA_READS}" > "fasta_read_counts/${MIN_NAME}_fasta_readcount.tsv"
echo "FASTA reads for $MIN_NAME: $FASTA_READS"


###########################################
# SUMMARY COUNT: count occurrences per reference (column 2)
###########################################
awk '{counts[$2]++} END {for (seq in counts) print seq "\t" counts[seq]}' "filtered_results/${MIN_NAME}_filtered.tsv" | sort -k2,2nr > "summary_counts/${MIN_NAME}_summary.tsv"
echo "Summary counts written to summary_counts/${MIN_NAME}_summary.tsv"

echo "ALL DONE: $MIN_NAME"
date



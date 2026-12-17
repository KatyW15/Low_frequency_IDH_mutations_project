#!/bin/bash

export SLURM_ARRAY_TASK_ID=206

# Loading the modules and activate the environment:
module purge
module load miniforge
conda activate BLAST_env


# Making sure to send the caches to /scratch so that we do not fill $HOME and /tmp

export TMP=/gpfs/alpine1/scratch/$USER/cache_dir
mkdir -pv $TMP
export TEMP=$TMP
export TMPDIR=$TMP
export TEMPDIR=$TMP
export PIP_CACHE_DIR=$TMP

set -euo pipefail



###############################################
# USER CONFIG (edit paths if needed)
###############################################

date

# working directory 
WORK_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/temp_wd/"
#mkdir -p "$WORK_DIR"
cd $WORK_DIR
echo "work dir: $WORK_DIR"

# FASTQ directory
echo "trying to generate SCR_DIR variable"
SCR_DIR="/pl/active/Dermatology_WangLab/WES_FASTQ_Files/cancer"
echo "FASTQ dir: $SCR_DIR"

# output combined FASTA directory 
OUT_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/temp_wd/FASTAs"
mkdir -p "$OUT_DIR"
echo "output folder: $OUT_DIR"


# Outputing the fastq file names in a text file:
# only pull file names for Read 1 - then run R1 and R2 -> combined fasta
# ls "$SCR_DIR"/*_R1*fastq.gz  > fastq_list_of_files.txt

# Getting the line number corresponding to the file
export line_number=$SLURM_ARRAY_TASK_ID #each array runs a file based on the array num
echo "array number $SLURM_ARRAY_TASK_ID"
FILE=`sed -n ${line_number}p $WORK_DIR/fastq_list_of_files.txt`

echo "FILE: $FILE"
date


## setup
BASENAME=$(basename "$FILE")
SAMPLE=$(basename "$FILE" | sed -E 's/\.fastq\.gz$//')
MIN_NAME=$(basename "$FILE" | sed -E 's/_R[12](_001)?\.fastq\.gz$//')

echo "SAMPLE: $SAMPLE"
echo "BASENAME: $BASENAME"
echo "MIN_NAME: $MIN_NAME"

#sanity check, make sure FILE is populating before continuing
[[ -z "$FILE" ]] && { echo "Error: FILE not found" >&2; exit 1; }

  ##########################################
  # COMBINE R1 + R2 FASTQ.GZ → FASTA (streaming)
  ##########################################

echo "Converting and combining R1 + R2 FASTQ → FASTA..."
echo "Sample: $MIN_NAME"
echo "SCR_DIR: $SCR_DIR"

#populate FASTQ file names
R1_FASTQ=$(compgen -G "$SCR_DIR/${MIN_NAME}"*_R1*.fastq.gz | head -n 1)
echo "checkpoint 1"
echo "R1: $R1_FASTQ"
R2_FASTQ=$(compgen -G "$SCR_DIR/${MIN_NAME}"*_R2*.fastq.gz | head -n 1)
echo "R2: $R2_FASTQ"

  if [[ -z "$R1_FASTQ" || -z "$R2_FASTQ" ]]; then
    echo "ERROR: Could not find both R1 and R2 FASTQ files for $MIN_NAME"
    echo "R1 found: $R1_FASTQ"
    echo "R2 found: $R2_FASTQ"
    exit 1
  fi

COMBINED_FASTA="$OUT_DIR/${MIN_NAME}_combined.fasta"
echo "$COMBINED_FASTA"
#sanity check, make sure MIN_NAME is populating before combining
[[ -z "$MIN_NAME" ]] && { echo "Error: MIN_NAME not found" >&2; exit 1; }

  if [[ ! -f "$COMBINED_FASTA" ]]; then
    echo "Files:"
    echo "  R1: $R1_FASTQ"
    echo "  R2: $R2_FASTQ"
    echo "→ $COMBINED_FASTA"

    gzip -vvv -dc "$R1_FASTQ" "$R2_FASTQ" \
      | seqtk seq -A - \
      > "$COMBINED_FASTA"
  else
    echo "[SKIP] Combined FASTA exists: $COMBINED_FASTA"
  fi

  #check file isn't empty
  [[ -s "$COMBINED_FASTA" ]] || { echo "ERROR: Combined FASTA is empty"; exit 1; }


  ###########################################
  # CLEAN UP FASTQ + FASTA to save space (resumable)
  ###########################################
## this version doesn't make fastq or individual fasta files that need to be cleaned up
  # Only remove if combined fasta was made (ensures data was consumed)
#  if [ -f "$COMBINED_FASTA" ]; then
#    rm -f "${SAMPLE}"*_R1_001.fastq \
#          "${SAMPLE}"*_R2_001.fastq \
#          "${SAMPLE}"*_R1_001.fasta \
#          "${SAMPLE}"*_R2_001.fasta 
#    echo "Cleaned intermediate files for $SAMPLE."
#  fi

echo "Completed: $COMBINED_FASTA"
echo "we made it!!!"
date

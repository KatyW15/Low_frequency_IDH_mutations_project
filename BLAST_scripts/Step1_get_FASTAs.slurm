#!/bin/bash -l

#SBATCH --job-name=BLAST_Step1_get_FASTA 	# Job name
#SBATCH --output=/scratch/alpine/%u/IDH_mut_BLAST/WES_melanoma/BLAST_slurm_out/BLAST_Step1_%j.out 		# Job output file name
#SBATCH --error=/scratch/alpine/%u/IDH_mut_BLAST/WES_melanoma/BLAST_slurm_out/BLAST_Step1_%j.err 		# Job error file name
#SBATCH --partition=amilan 			    # Main CPU partition
#SBATCH --qos=normal 				    # https://curc.readthedocs.io/en/latest/running-jobs/job-resources.html
#SBATCH --account=amc-general 			# Anschutz Medical campus account on Alpine 
#SBATCH --nodes=1 				        # Requesting only 1 node since there is no software for pipeline distribution (MPI)
#SBATCH --ntasks=1 			        	# Requesting 64 cores which is the maximum amount on a CPU partition
#SBATCH --cpus-per-task=1			    # like threads, used for $SLURM_CPUS_PER_TASK later
#SBATCH --time=00:20:00 			    # Job run time max
#SBATCH --mail-type=FAIL,END	 		# Send an email when the job begins and when it ends running [BEGIN,FAIL,END]
#### specified in job in chain head script #SBATCH --array=1-241 				    # Adding job arrays


###
# usage:
# Step1_get_FASTAs.slurm $WORK_DIR $SCR_DIR
# $1 = work dir (one for each set of samples)
# $2 = directory with all .fastq.gz files
###
echo "$1"
echo "$2"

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
# USER CONFIG (edit paths if needed)
###############################################

date

# working directory 
WORK_DIR=$1
#mkdir -p "$WORK_DIR"
cd $WORK_DIR
echo "work dir: $WORK_DIR"

# FASTQ directory
SCR_DIR=$2
echo "FASTQ dir: $SCR_DIR"

# output combined FASTA directory 
OUT_DIR="${WORK_DIR}/FASTAs"
mkdir -p "$OUT_DIR"
echo "output folder: $OUT_DIR"


# Outputing the fastq file names in a text file:
# only pull file names for Read 1 - then run R1 and R2 -> combined fasta
# ls "$SCR_DIR"/*_R1*fastq.gz  > fastq_list_of_files.txt

# Getting the line number corresponding to the file
export line_number=$SLURM_ARRAY_TASK_ID #each array runs a file based on the array num
echo "array number $SLURM_ARRAY_TASK_ID"
## FILE=`sed -n ${line_number}p ${WORK_DIR}/Step1_fastq_list_of_files.txt`
FILE=$(ls ${SCR_DIR}/*_R1*fastq.gz | sed -n "${line_number}p")  ##this removes the need to make an intermediate file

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

    gzip --verbose -dc "$R1_FASTQ" "$R2_FASTQ" \
      | seqtk seq -A - \
      > "$COMBINED_FASTA"
  else
    echo "[SKIP] Combined FASTA exists: $COMBINED_FASTA"
  fi

  #check file isn't empty
  [[ -s "$COMBINED_FASTA" ]] || { echo "ERROR: Combined FASTA is empty"; exit 1; }



echo "Completed: $COMBINED_FASTA"
date

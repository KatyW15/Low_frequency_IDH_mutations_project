#!/bin/bash -l

#SBATCH --job-name=BLAST_Step3                          # Job name
#SBATCH --output=slurm_out/BLAST_Step3_%j.out              # Job output file name
#SBATCH --error=slurm_out/BLAST_Step3_%j.err               # Job error file name
#SBATCH --partition=amilan                              # Main CPU partition
#SBATCH --qos=normal                                    # https://curc.readthedocs.io/en/latest/running-jobs/job-resources.html
#SBATCH --account=amc-general                           # Anschutz Medical campus account on Alpine 
#SBATCH --nodes=1                                       # Requesting only 1 node since there is no software for pipeline distribution (MPI)
#SBATCH --ntasks=4                                      # max 64 cores on a CPU partition
#SBATCH --cpus-per-task=1                               # like threads kinda, used for $SLURM_CPUS_PER_TASK later
#SBATCH --mem=4GB                                       # total RAM memory request
#SBATCH --time=01:00:00                                 # Job run time max
#SBATCH --mail-type=FAIL,END                            # Send an email when the job begins and when it ends running [BEGIN,FAIL,END]



###
# usage:
# sbatch Step3_make_final_summary_table.slurm $WORK_DIR "sample_name"
# $1 = work dir (one for each set of samples)
# $2 = name for first part of final output table name ("${OUT_DIR}/${2}_final_BLAST_IDH_summary.tsv")
###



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
WORK_DIR=$1
cd $WORK_DIR
echo "work dir: $WORK_DIR"


# output combined FASTA directory 
OUT_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_results"
mkdir -p "$OUT_DIR"
echo "output folder: $OUT_DIR"



#sanity check, make sure variables are populating before continuing
[[ -z "$WORK_DIR" ]] && { echo "Error: WORK_DIR not found" >&2; exit 1; }
[[ -z "$OUT_DIR" ]] && { echo "Error: OUT_DIR not found" >&2; exit 1; }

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


###############################################
# COMBINE ALL FASTA READCOUNT FILES
###############################################
echo "Combining fasta read counts..."
echo -e "Sample\tFASTA_Reads" > ${WORK_DIR}/fasta_read_counts/all_fasta_readcounts.tsv
for f in fasta_read_counts/*_fasta_readcount.tsv; do
  cat "$f" >> fasta_read_counts/all_fasta_readcounts.tsv
done


###############################################
# FINAL SUMMARY TABLE:
# Sample | Total_Reads | Reference_ID | Perfect_Matches | Percent | Percent_vs_WT
###############################################
echo "Creating final summary table..."
echo -e "Sample\tTotal_Reads\tReference_ID\tPerfect_Matches\tPercent\tPercent_vs_WT" > "${OUT_DIR}/${2}_final_BLAST_IDH_summary.tsv"

# Reference IDs that should use IDH2_WT as WT baseline
IDH2_GROUP=(
  "IDH2_WT"
  "IDH2R172K"
  "neg_ctl_IDH2R172K_AtoC"
  "neg_ctl_IDH2_1"
  "neg_ctl_IDH2_2"
  "neg_ctl_IDH2_3"
  "neg_ctl_IDH2_4"
)

for SUMMARY in ${WORK_DIR}/summary_counts/*_summary.tsv; do
  SAMPLE=$(basename "$SUMMARY" _summary.tsv)
  echo "working on: $SAMPLE"
  # Total reads for sample
  TOTAL_READS=$(awk -v S="$SAMPLE" '$1 == S {print $2}' ${WORK_DIR}/fasta_read_counts/all_fasta_readcounts.tsv)
  TOTAL_READS=${TOTAL_READS:-0}

  # Get both WT counts
  IDH1_WT_COUNT=$(awk '$1=="IDH1_WT"{print $2}' "$SUMMARY")
  IDH1_WT_COUNT=${IDH1_WT_COUNT:-0}

  IDH2_WT_COUNT=$(awk '$1=="IDH2_WT"{print $2}' "$SUMMARY")
  IDH2_WT_COUNT=${IDH2_WT_COUNT:-0}

  # Loop through each reference ID
  for REF in "${REFS[@]}"; do

    # Count perfect matches for this reference
    COUNT=$(awk -v R="$REF" '$1 == R {print $2}' "$SUMMARY")
    COUNT=${COUNT:-0}

    # Percent of total reads
    if [ "$TOTAL_READS" -gt 0 ]; then
      PERCENT=$(awk -v c="$COUNT" -v t="$TOTAL_READS" 'BEGIN {printf "%.6f", (c/t)*100}')
    else
      PERCENT=0
    fi

    ###############################################
    # Determine whether this reference uses IDH1_WT or IDH2_WT
    ###############################################
    USE_IDH2_WT=false
    for IDH2_REF in "${IDH2_GROUP[@]}"; do
      if [ "$REF" == "$IDH2_REF" ]; then
        USE_IDH2_WT=true
        break
      fi
    done

    # Compute Percent_vs_WT
    if [ "$USE_IDH2_WT" == true ]; then
      # Use IDH2_WT
      if [ "$IDH2_WT_COUNT" -eq 0 ]; then
        if [ "$COUNT" -gt 0 ]; then
          PERCENT_VS_WT="NA"
        else
          PERCENT_VS_WT="0"
        fi
      else
        PERCENT_VS_WT=$(awk -v c="$COUNT" -v w="$IDH2_WT_COUNT" 'BEGIN {printf "%.6f", (c/w)*100}')
      fi
    else
      # Default: use IDH1_WT
      if [ "$IDH1_WT_COUNT" -eq 0 ]; then
        if [ "$COUNT" -gt 0 ]; then
          PERCENT_VS_WT="NA"
        else
          PERCENT_VS_WT="0"
        fi
      else
        PERCENT_VS_WT=$(awk -v c="$COUNT" -v w="$IDH1_WT_COUNT" 'BEGIN {printf "%.6f", (c/w)*100}')
      fi
    fi

    # Write row
    echo -e "${SAMPLE}\t${TOTAL_READS}\t${REF}\t${COUNT}\t${PERCENT}\t${PERCENT_VS_WT}" >> "${OUT_DIR}/${2}_final_BLAST_IDH_summary.tsv"

  done

done

echo "Final summary written to $OUT_DIR"


echo "========================================"
echo "ALL SAMPLES PROCESSED AND EXPORTED"
echo "========================================"
date

#!/bin/bash

#SBATCH --account=amc-general
#SBATCH --job-name=IDH_paired_realign
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=40GB
#SBATCH --time=03:00:00
#SBATCH --output=slurm_out/Job_%A_%a_paired_realign.out
#SBATCH --error=slurm_out/Job_%A_%a_paired_realign.err
#SBATCH --array=1-27           # 7 set_1 samples + 20 set2 samples

##################
# Paired-end re-alignment for the IDH mate-concordance check
##################
## Same trimming/alignment as the LoFreq pipeline, except:
##  - fastp runs WITHOUT -m (no merging) and without -c (no correction), so R1
##    and R2 keep their own base calls in the overlap
##  - bowtie2 aligns R1/R2 as pairs (-1/-2) instead of unpaired (-U)
## Then idh_mate_concordance.py compares the R1 and R2 base at each IDH hotspot.
##
## Dependencies: fastp, bowtie2, samtools, python3 with pysam + scipy
##   (if pysam is missing: conda install -n LoFreq_env_3 -c bioconda pysam)
##
## After all array tasks finish, combine the per-sample tables:
##   awk 'FNR==1 && NR!=1 {next} 1' $WORK_DIR/concordance/*.tsv > $WORK_DIR/IDH_mate_concordance.tsv

#export to scratch
export TMP=/scratch/alpine/$USER/cache_dir
mkdir -pv $TMP
export TEMP=$TMP
export TMPDIR=$TMP
export TEMPDIR=$TMP

module purge
module load miniforge
conda activate LoFreq_env_3
module load samtools
module load bowtie2


#############
## VARIABLES
#############

WORK_DIR="/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/paired_mate_concordance"

DATA_DIRS=(
    "/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set_1"
    "/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set2"
)

REF=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/GRCh38_noalt_as/GRCh38_noalt_as

# copy these two files to the cluster: scripts/QC_scripts/idh_mate_concordance.py and the sample key from the project root
CONCORDANCE_PY=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/idh_mate_concordance.py
SAMPLE_KEY="/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/Angiosarcoma sample key.csv"

mkdir -p "$WORK_DIR"/fastp_out "$WORK_DIR"/bowtie2_out "$WORK_DIR"/concordance


### pick this task's sample from both data dirs ###
R1=$(ls "${DATA_DIRS[0]}"/*_R1*.fastq.gz "${DATA_DIRS[1]}"/*_R1*.fastq.gz | sort | sed -n "${SLURM_ARRAY_TASK_ID}p")
R2=${R1/_R1/_R2}
FILE_PREFIX=$(basename "$R1" | sed -E 's/_R1.*\.fastq\.gz$//')
echo "array task $SLURM_ARRAY_TASK_ID: $FILE_PREFIX"
echo "R1: $R1"
echo "R2: $R2"

if [[ ! -f "$R1" || ! -f "$R2" ]]; then
    echo "ERROR: Missing R1 or R2 for $FILE_PREFIX"
    exit 1
fi

R1trim=${WORK_DIR}/fastp_out/${FILE_PREFIX}_R1.flt.fq.gz
R2trim=${WORK_DIR}/fastp_out/${FILE_PREFIX}_R2.flt.fq.gz
BAM=${WORK_DIR}/bowtie2_out/${FILE_PREFIX}.paired.bam


##########
### SCRIPT
##########

# quality filter and adapter trim only -- no merging, no overlap correction
fastp -w $SLURM_CPUS_PER_TASK --in1 $R1 --in2 $R2 --out1 $R1trim --out2 $R2trim \
    -j ${WORK_DIR}/fastp_out/${FILE_PREFIX}.fastp.json -h ${WORK_DIR}/fastp_out/${FILE_PREFIX}.fastp.html
echo "fastp complete"

# align as pairs
bowtie2 --very-sensitive-local --rg-id $FILE_PREFIX --rg SM:$FILE_PREFIX --rg LB:GRC --rg DS:NovaSeq6000 --rg PL:ILLUMINA \
    -p $SLURM_CPUS_PER_TASK -x $REF -1 $R1trim -2 $R2trim | samtools sort -@ 8 -m 4G -o $BAM -
samtools index $BAM
samtools flagstat $BAM > ${BAM%.bam}.flagstat.txt
echo "bowtie2 complete"

# R1 vs R2 comparison at the IDH hotspots
python3 $CONCORDANCE_PY --sample-key "$SAMPLE_KEY" -o ${WORK_DIR}/concordance/${FILE_PREFIX}.tsv $BAM
echo "mate concordance complete"

echo "Finished processing sample: $FILE_PREFIX"
date

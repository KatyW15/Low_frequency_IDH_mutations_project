#!/bin/bash

#SBATCH --account=amc-general
#SBATCH --job-name=final_IDH_analysis
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=40GB
#SBATCH --time=03:00:00
#SBATCH --output=slurm_out/Job_%A_%a_final_IDH.out
#SBATCH --error=slurm_out/Job_%A_%a_final_IDH.err
#SBATCH --array=1-42          #set1 (7) + set2 (20) + set3/visceral (15) = 42 samples

#export to scratch
export TMP=/scratch/alpine/$USER/cache_dir
mkdir -pv $TMP
export TEMP=$TMP
export TMPDIR=$TMP
export TEMPDIR=$TMP
export PIP_CACHE_DIR=$TMP

module purge
module load miniforge
conda activate LoFreq_env_3
module load samtools
module load bowtie2



##################
# Final IDH hotspot pipeline
##################
## fastp (merge pairs) -> bowtie2 (merged reads only) -> bcftools mpileup + LoFreq
## at the IDH1 R132 / IDH2 R140 / IDH2 R172 hotspot bases only (IDH_hotspots_hg38.bed).
## All three data sets are processed in one array; every output folder holds
## results for all samples regardless of set.
##
## Dependencies
## - fastp
## - bowtie2
## - samtools
## - bcftools
## - lofreq
##
## After all array tasks finish, build the results tables with:
## python3 final_IDH_results_tables.py
## (or submit with: sbatch --dependency=afterok:<this job id> ...)


#############
## VARIABLES
#############

# output dir (shared by all sets)
FINAL_DIR="/scratch/alpine/$USER/IDH_mut_analysis/final_IDH_analysis"
mkdir -p $FINAL_DIR

# data dirs, as "set_label:path"
DATA_DIRS=(
    "set1:/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set_1"
    "set2:/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set2"
    "set3:/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set3"
)


### populate variables from given directories ###
# one line per sample across all sets: "<set_label><TAB><R1 path>"
# (sort -u per dir so a file matching both _1 and _R1 globs is only listed once)
SAMPLE_LIST=$(for entry in "${DATA_DIRS[@]}"; do
    set_label=${entry%%:*}
    dir=${entry#*:}
    ls ${dir}/*{_1,_R1}*.fastq.gz 2>/dev/null | sort -u | sed "s|^|${set_label}\t|"
done)
echo "total samples found: $(echo "$SAMPLE_LIST" | grep -c .)"

# Getting the line number corresponding to the file
export line_number=$SLURM_ARRAY_TASK_ID #each array runs a file based on the array num
echo "array number $SLURM_ARRAY_TASK_ID"
LINE=$(echo "$SAMPLE_LIST" | sed -n "${line_number}p")
if [[ -z "$LINE" ]]; then
    echo "ERROR: no sample for array task $SLURM_ARRAY_TASK_ID"
    exit 1
fi
SET_LABEL=$(echo "$LINE" | cut -f1)
SAMPLE=$(echo "$LINE" | cut -f2)
FILE_PREFIX=$(basename "$SAMPLE" | sed -E 's/_R?[12].*\.fastq.gz$//')
for entry in "${DATA_DIRS[@]}"; do
    [[ ${entry%%:*} == "$SET_LABEL" ]] && DATA_DIR=${entry#*:}
done
echo "working on sample: $FILE_PREFIX ($SET_LABEL, $DATA_DIR)"

#pull out R1 and R2 full file paths
R1=$(find "$DATA_DIR" -type f \( -name "${FILE_PREFIX}*_1*.fastq.gz" -o -name "${FILE_PREFIX}*_R1*.fastq.gz" \) | head -n 1)
R2=$(find "$DATA_DIR" -type f \( -name "${FILE_PREFIX}*_2*.fastq.gz" -o -name "${FILE_PREFIX}*_R2*.fastq.gz" \) | head -n 1)
echo "R1: $R1"
echo "R2: $R2"

#quit if R1 or R2 is missing
if [[ -z "$R1" || -z "$R2" ]]; then
    echo "ERROR: Missing R1 or R2 for $FILE_PREFIX"
    exit 1
fi


# set output file names
R1trim=${FINAL_DIR}/fastp_out/${FILE_PREFIX}_R1.flt.fq.gz
R2trim=${FINAL_DIR}/fastp_out/${FILE_PREFIX}_R2.flt.fq.gz
MERGED=${FINAL_DIR}/fastp_out/${FILE_PREFIX}_merged.flt.fq.gz
BAM=${FINAL_DIR}/bowtie2_out/${FILE_PREFIX}.bam


# reference files
REF=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/GRCh38_noalt_as/GRCh38_noalt_as
REFFASTA=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/hg38_FASTAs/hg38_ref.fa
## 6 hotspot bases (0-based BED): IDH1 c.394/c.395, IDH2 c.419, IDH2 c.514/c.515/c.516
IDH_HOTSPOTS=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/IDH_hotspots_hg38.bed

#make sure all output folders exist
mkdir -p "$FINAL_DIR"/fastp_out "$FINAL_DIR"/bowtie2_out "$FINAL_DIR"/bcftools_out "$FINAL_DIR"/lofreq_out "$FINAL_DIR"/sample_manifest

# record which set this sample came from (used by final_IDH_results_tables.py)
printf "set\tfile_id\tR1\tR2\n%s\t%s\t%s\t%s\n" "$SET_LABEL" "$FILE_PREFIX" "$R1" "$R2" > ${FINAL_DIR}/sample_manifest/${FILE_PREFIX}.tsv


##########
### SCRIPT
##########

# quality filter, trim and merge overlapping pairs
fastp -w $SLURM_CPUS_PER_TASK -m --in1 $R1 --in2 $R2 --merged_out $MERGED --out1 $R1trim --out2 $R2trim -j ${FINAL_DIR}/fastp_out/${FILE_PREFIX}.fastp.json -h ${FINAL_DIR}/fastp_out/${FILE_PREFIX}.fastp.html
echo "fastp complete"

# align to reference: merged reads only (unmerged R1/R2 are not aligned)
bowtie2 --very-sensitive-local --rg-id $FILE_PREFIX --rg SM:$FILE_PREFIX --rg LB:GRC --rg DS:NovaSeq6000 --rg PL:ILLUMINA  -p $SLURM_CPUS_PER_TASK -x $REF -U $MERGED | samtools sort -@ 8 -m 4G -o $BAM -
samtools index $BAM
echo "bowtie2 complete"

# mpileup at the IDH hotspot bases
bcftools mpileup -d 200000 -a AD,ADF,ADR -R $IDH_HOTSPOTS -f $REFFASTA $BAM > ${FINAL_DIR}/bcftools_out/${FILE_PREFIX}_IDH_hotspots.vcf
echo "bcftools complete"

# LoFreq at the IDH hotspot bases (default filter)
lofreq call --force-overwrite -a 0.05 -f $REFFASTA -o ${FINAL_DIR}/lofreq_out/${FILE_PREFIX}_IDH_hotspots.vcf -l $IDH_HOTSPOTS $BAM
echo "lofreq complete"

echo "Finished processing sample: $FILE_PREFIX"
date

#!/bin/bash

#SBATCH --account=amc-general
#SBATCH --job-name=IDH_old_admira_set1
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --mem=40GB
#SBATCH --time=03:00:00 
#SBATCH --output=slurm_out/Job_%J_LoFreq_old_set1.out
#SBATCH --error=slurm_out/Job_%J_LoFreq_old_set1.err
#SBATCH --array=1-7           #14 files / 2 reads = 7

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
#module load perl
module load samtools
module load bowtie2



##################
# LoFreq pipeline
##################
## This script pipes read trimming, alignment using bowtie2, variant calling using lofreq, and variant annotation together
## Dependencies
## - fastp
## - bowtie2
## - bcftools
## - lofreq
## - samtools
## - vcf2maf
## - perl
##
## This script is built for running on a slurm based cluster but can be easily edited to run on any unix-based system
##
## Usage:
## oncozoom_analysis.sh /path/list_of_file_names.txt
## 
## file_prefix is the fastq filename before the R1 or R2


#############
## VARIABLES
#############

# work dir 
WORK_DIR="/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/redo_old_set1_data"
mkdir -p $WORK_DIR
#cd $WORK_DIR    #move to wd so that if anything isn't correctly filed it will end up here


# data dir
DATA_DIR="/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set_1"  #NEED TO CHANGE DIR TO MATCH DATA


### populate variables from given directories ###
# Getting the line number corresponding to the file
export line_number=$SLURM_ARRAY_TASK_ID #each array runs a file based on the array num
echo "array number $SLURM_ARRAY_TASK_ID"
SAMPLE=$(ls ${DATA_DIR}/*{_1,_R1}*.fastq.gz 2>/dev/null | sed -n "${line_number}p")  ##this removes the need to make an intermediate file
FILE_PREFIX=$(basename "$SAMPLE" | sed -E 's/_R?[12].*\.fastq.gz$//')
echo "working on sample: $FILE_PREFIX"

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
R1trim=${WORK_DIR}/fastp_out/${FILE_PREFIX}_R1.flt.fq.gz
R2trim=${WORK_DIR}/fastp_out/${FILE_PREFIX}_R2.flt.fq.gz
BAM=${WORK_DIR}/bowtie2_out/${FILE_PREFIX}.bam


# reference files
REF=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/GRCh38_noalt_as/GRCh38_noalt_as
REFFASTA=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/hg38_FASTAs/hg38_ref.fa
IDH_POS=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/IDH_positions.txt
##switch to run just IDH mutants or whole oncozoom panel
BED=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/hg38_OncoZoom_Panel.clean.bed
IDH_BED=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/IDH_only_mut_from_oncozoom.bed
IDH_LOCAL=/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/IDH_mut_20bp_windows.bed

#make sure all output folders exist
mkdir -p "$WORK_DIR"/fastp_out "$WORK_DIR"/bowtie2_out "$WORK_DIR"/bcftools_out "$WORK_DIR"/lofreq_out "$WORK_DIR"/filtered "$WORK_DIR"/maf_out "$WORK_DIR"/bam_readcount_out/


##########
### SCRIPT
##########

# quality filter and trim
fastp -w $SLURM_CPUS_PER_TASK -m --in1 $R1 --in2 $R2 --merged_out ${WORK_DIR}/fastp_out/${FILE_PREFIX}_merged.flt.fq.gz --out1 $R1trim --out2 $R2trim -j ${WORK_DIR}/fastp_out/${FILE_PREFIX}.fastp.json -h ${WORK_DIR}/fastp_out/${FILE_PREFIX}.fastp.html
echo "fastp complete"

# align to reference Oct 7 2026: removed R1 and R2, only merged reads now
bowtie2 --very-sensitive-local --rg-id $FILE_PREFIX --rg SM:$FILE_PREFIX --rg LB:GRC --rg DS:NovaSeq6000 --rg PL:ILLUMINA  -p $SLURM_CPUS_PER_TASK -x $REF -U ${WORK_DIR}/fastp_out/${FILE_PREFIX}_merged.flt.fq.gz | samtools sort -@ 8 -m 4G -o $BAM -
samtools index $BAM
echo "bowtie2 complete"


# mpileup calls
mkdir -p ${WORK_DIR}/bcftools_out/IDH_exact_positions ${WORK_DIR}/bcftools_out/IDH_20bp_windows ${WORK_DIR}/bcftools_out/IDH_regions
## just the specific IHD mut bases
bcftools mpileup -d 200000 -a AD,ADF,ADR -R $IDH_POS -f $REFFASTA $BAM > ${WORK_DIR}/bcftools_out/IDH_exact_positions/${FILE_PREFIX}_IDH_only.vcf
## IDH mut location +- 10bp on either side for logo graphs
bcftools mpileup -d 200000 -a AD,ADF,ADR -R $IDH_LOCAL -f $REFFASTA $BAM > ${WORK_DIR}/bcftools_out/IDH_20bp_windows/${FILE_PREFIX}_IDH_20bp_window.vcf
## whole oncozoom IDH window
bcftools mpileup -d 200000 -a AD,ADF,ADR -R $IDH_BED -f $REFFASTA $BAM > ${WORK_DIR}/bcftools_out/IDH_regions/${FILE_PREFIX}_IDH_region.vcf
echo "bcftools complete"

# LoFreq calls
mkdir -p ${WORK_DIR}/lofreq_out/oncozoom ${WORK_DIR}/lofreq_out/IDH_regions ${WORK_DIR}/lofreq_out/IDH_20bp_windows ${WORK_DIR}/lofreq_out/IDH_20bp_windows_nofilter ${WORK_DIR}/lofreq_out/IDH_exact_positions
##LoFreq for whole oncozoom panel
lofreq call --force-overwrite -a 0.05 -f $REFFASTA -o ${WORK_DIR}/lofreq_out/oncozoom/${FILE_PREFIX}.vcf -l $BED $BAM
##LoFreq for just IDH oncozoom regions
lofreq call --force-overwrite -a 0.05 -f $REFFASTA -o ${WORK_DIR}/lofreq_out/IDH_regions/${FILE_PREFIX}.vcf -l $IDH_BED $BAM
##LoFreq for just IDH 20bp windows
lofreq call --force-overwrite -a 0.05 -f $REFFASTA -o ${WORK_DIR}/lofreq_out/IDH_20bp_windows/${FILE_PREFIX}.vcf -l $IDH_LOCAL $BAM
    #no filter: keep all base qualities, no BAQ, no significance cutoff, skip LoFreq's default filter
lofreq call --force-overwrite -q 0 -Q 0 -B -a 1 -b 1 --no-default-filter -f $REFFASTA -o ${WORK_DIR}/lofreq_out/IDH_20bp_windows_nofilter/${FILE_PREFIX}.vcf -l $IDH_LOCAL $BAM
##LoFreq for just IDH positions exactly
lofreq call --force-overwrite -a 0.05 -f $REFFASTA -o ${WORK_DIR}/lofreq_out/IDH_exact_positions/${FILE_PREFIX}.vcf -l $IDH_POS $BAM
echo "lofreq complete"

# filter LoFreq variants by frequency (0.01 = 1% VAF, 0.001 = 0.1% VAF)
# for whole oncozoom panel only
awk '{if($0 ~ /^#/) {print $0} else {split($8, a, ";"); split(a[2], b, "="); if(b[2]>=0.001){print $0}}}' ${WORK_DIR}/lofreq_out/oncozoom/${FILE_PREFIX}.vcf > ${WORK_DIR}/filtered/${FILE_PREFIX}.flt.vcf
echo "LoFreq filter complete"

# bam-readcount
mkdir -p ${WORK_DIR}/bam_readcount_out/oncozoom ${WORK_DIR}/bam_readcount_out/IDH_20bp_window
## prep: bam-readcount wants 1-based "chrom start end"; the panel BED is 0-based.
## Each array task writes its own copy so tasks don't overwrite each other's file.
PANEL_REGIONS=${TMP}/oncozoom_panel_regions_${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}.txt
awk 'BEGIN{OFS="\t"} {print $1, $2+1, $3}' $BED > $PANEL_REGIONS

# per sample (the same bowtie2 BAMs LoFreq used)
bam-readcount \
    -f $REFFASTA \
    -l $PANEL_REGIONS \
    -q 20 \
    -b 30 \
    -d 1000000 \
    -w 1 \
    $BAM > ${WORK_DIR}/bam_readcount_out/oncozoom/${FILE_PREFIX}.readcount.tsv
rm -f $PANEL_REGIONS

bam-readcount -f $REFFASTA -l $IDH_LOCAL -w 1 -q 0 -b 0 $BAM \
  > ${WORK_DIR}/bam_readcount_out/IDH_20bp_window/${FILE_PREFIX}_logo_windows.readcount.tsv \
  2> ${WORK_DIR}/bam_readcount_out/IDH_20bp_window/${FILE_PREFIX}_logo_windows.readcount.log


# subset name (for WES this is the MB number)
#ID=`echo $FILE_PREFIX | perl -ne 'if(/(MB_?[0-9]+)/){print $1}'`
#echo "ID: $ID"
#for non MB id's, replace with file prefix
if [[ -z "$ID" ]]; then
    echo "set ID = File prefix (${FILE_PREFIX})"
    ID=$FILE_PREFIX
fi

# annotate variants
#echo "Using perl at: $(which perl)"
vcf2maf.pl --vep-overwrite --ncbi-build GRCh38 --ref-fasta $REFFASTA --input-vcf ${WORK_DIR}/filtered/${FILE_PREFIX}.flt.vcf --output-maf ${WORK_DIR}/maf_out/$FILE_PREFIX.vep.maf --tumor-id "$ID" --vep-data /projects/$USER/vep_cache --vep-path /projects/$USER/software/anaconda/envs/LoFreq_env_3/bin
echo "vcf2maf complete"

echo "Finished processing sample: $FILE_PREFIX"
date

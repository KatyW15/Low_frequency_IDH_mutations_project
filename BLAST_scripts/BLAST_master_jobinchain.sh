#!/bin/bash -l

# to run manually:
#sbatch Step2_split_FASTAs_BLAST.slurm /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WEScancer
#sbatch Step2_split_FASTAs_BLAST.slurm /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WESnormal
#
#sbatch Step3_make_final_summary_table.slurm /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WEScancer "WES_tumor"
#sbatch Step3_make_final_summary_table.slurm /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WESnormal "WES_normal"


# Setting up sbatch to avoid dependency error
alias sbatch='sbatch --export=NONE'

### WES cancer samples ###
WORK_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WEScancer"
mkdir -p $WORK_DIR
echo "work dir: $WORK_DIR"

# Phase 1
DATA_DIR="/pl/active/Dermatology_WangLab/WES_FASTQ_Files/cancer"
##ls ${DATA_DIR}/*_R1*fastq.gz  > ${WORK_DIR}/Step1_fastq_list_of_files.txt
NUM_FILES=`ls ${DATA_DIR}/*_R1*fastq.gz | wc -l`

echo "$DATA_DIR"
echo "number of files: $NUM_FILES"

tmp1=$(sbatch --array=1-$NUM_FILES Step1_get_FASTAs.slurm $WORK_DIR $DATA_DIR)  #pass in file paths as arguments
jid1=`echo ${tmp1##* }`


# Phase 2
##ls ${WORK_DIR}/FASTAs/*.fasta  > ${WORK_DIR}/Step2_list_of_fasta_files.txt

tmp2=$(sbatch --array=1-$NUM_FILES --dependency=afterany:$jid1 Step2_split_FASTAs_BLAST.slurm $WORK_DIR)
jid2=`echo ${tmp2##* }`

#Phase 3
tmp3=$(sbatch --dependency=afterany:$jid2 Step3_make_final_summary_table.slurm $WORK_DIR "WES_tumor")
jid3=`echo ${tmp3##* }`


### WES normal samples ###
WORK_DIR_2="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd_WESnormal"
mkdir -p $WORK_DIR_2
DATA_DIR_2="/pl/active/Dermatology_WangLab/WES_FASTQ_Files/normal"
##ls ${DATA_DIR_2}/*_R1*fastq.gz  > /scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_temp_wd/normal_fastq_list_of_files.txt
NUM_FILES_2=`ls ${DATA_DIR_2}/*_R1*fastq.gz | wc -l`


# Phase 1
tmp4=$(sbatch --array=1-$NUM_FILES_2 Step1_get_FASTAs.slurm $WORK_DIR_2 $DATA_DIR_2 )
jid4=`echo ${tmp4##* }`


# Phase 2
##ls ${WORK_DIR}/FASTAs/*.fasta  > ${WORK_DIR}/Step2_list_of_fasta_files.txt

tmp5=$(sbatch --array=1-$NUM_FILES_2 --dependency=afterany:$jid4 Step2_split_FASTAs_BLAST.slurm $WORK_DIR_2)
jid5=`echo ${tmp5##* }`


#Phase 3
tmp6=$(sbatch --dependency=afterany:$jid5 Step3_make_final_summary_table.slurm $WORK_DIR_2 "WES_normal")
jid6=`echo ${tmp6##* }`



#!/bin/bash
#SBATCH -J FastQC_set1
#SBATCH --partition acpu
#SBATCH --account=amc-general
#SBATCH --qos=cpu-normal
#SBATCH -n 1 -c 2
#SBATCH --mem=8GB
#SBATCH -t 01:00:00
#SBATCH --array=1-14  ##set1 = 14, set2 = 40



module purge
module load fastqc

DATA_DIR="/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/set_1"
FILE_LIST="/pl/active/Dermatology_WangLab/Admira_hotspot_amplicon_seq_for_IDH/file_names_set1.txt"
OUT_DIR="/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/report/visceral_angiosarcomas/QC/fastQC"

#get file that's same line as array num
FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" $FILE_LIST)

#run fastqc for that file and put results in out dir
fastqc "${DATA_DIR}/${FILE}" -o ${OUT_DIR}


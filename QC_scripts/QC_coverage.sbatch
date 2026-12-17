#!/bin/bash
#SBATCH --account=amc-general
#SBATCH --job-name=coverage_set1and2
#SBATCH --qos=cpu-normal
#SBATCH --partition=acpu
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4GB
#SBATCH --time=00:30:00 
#SBATCH --output=slurm_out/Job_%J_coverage_set1.out
#SBATCH --error=slurm_out/Job_%J_coverage_set1.err
#SBATCH --array=1-27           ##set1 = 7 samples, set 2 = 20 samples, total = 27


module purge
module load samtools
module load python  ## needed for parsing fastp .json below; remove/adjust if python3 is already on PATH without a module

#### Variables
HOTSPOT_BED="/projects/$USER/IDH_low_frequency_mut/LoFreq_pipeline/hg38_OncoZoom_Panel.clean.bed"
OUT_DIR="/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/report/QC/coverage"
FILE_LIST="/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/report/QC/bam_file_list.txt"
FASTP_DIRS=(
    "/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/redo_old_set1_data/fastp_out"
    "/scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/redo_old_set2_data/fastp_out"
)

mkdir -p $OUT_DIR

#### get file that matches array num
FILE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$FILE_LIST")
SAMPLE=$(basename "$FILE" .bam)

#### locate this sample's fastp json (sample may be in either the set1 or set2 fastp_out dir)
FASTP_JSON=""
for DIR in "${FASTP_DIRS[@]}"; do
    if [ -f "${DIR}/${SAMPLE}.fastp.json" ]; then
        FASTP_JSON="${DIR}/${SAMPLE}.fastp.json"
        break
    fi
done

if [ -z "$FASTP_JSON" ]; then
    echo "ERROR: no fastp json found for sample ${SAMPLE} in: ${FASTP_DIRS[*]}" >&2
    exit 1
fi

#### raw reads (R1+R2 combined, pre-filtering) and reads passed fastp's filter, pulled straight from the json (more reliable than parsing the .err log, which requires matching each sample to its own job ID)
RAW_READS=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['summary']['before_filtering']['total_reads'])" "$FASTP_JSON")
PASSED_READS=$(python3 -c "import json,sys; print(json.load(open(sys.argv[1]))['filtering_result']['passed_filter_reads'])" "$FASTP_JSON")

#### mapped reads: counted directly from the bowtie2 bam used for coverage below (samtools view -F4 excludes only the "unmapped" flag), so this always matches the exact bam being scored and needs no job-ID lookup
MAPPED_READS=$(samtools view -c -F 4 "$FILE")

#### Run samtools bedcov and append the read-count columns to every region row
## ex: samtools bedcov -c hotspot_panel.bed mapped_reads.bam > output.bed
## appended columns (in order): raw_reads, passed_filter_reads, mapped_reads
####
samtools bedcov -c "$HOTSPOT_BED" "$FILE" \
    | awk -v raw="$RAW_READS" -v passed="$PASSED_READS" -v mapped="$MAPPED_READS" 'BEGIN{OFS="\t"} {print $0, raw, passed, mapped}' \
    > ${OUT_DIR}/${SAMPLE}_coverage.bed


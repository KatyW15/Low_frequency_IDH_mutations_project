#!/bin/bash
set -euo pipefail
date

###############
# Alpine setup
###############
#module load anaconda
#conda activate BLAST_env

#Export TMP=/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/temp_wd/



###############################################
# USER CONFIG (edit paths if needed)
###############################################

# FASTQ.gz directory
SRC_DIR="/pl/active/Dermatology_WangLab/WES_FASTQ_Files/test/"

# working directory 
WORK_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/temp_wd/"
mkdir -p "$WORK_DIR"

# Reference file (ensure this file is present in WORK_DIR)
REF="IDH1_three_mutants_w_controls.fasta"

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
  "neg_ctl_IDH2R172K_AtoG"
  "neg_ctl_IDH2_1"
  "neg_ctl_IDH2_2"
  "neg_ctl_IDH2_3"
  "neg_ctl_IDH2_4"
  "all_ATCG_neg_ctl"
)

# Output export directory on Windows
WIN_OUT_DIR="/scratch/alpine/$USER/IDH_mut_BLAST/WES_melanoma/BLAST_results"
mkdir -p "$WIN_OUT_DIR"

###############################################
# PREP: build BLAST DB
###############################################
echo "Building BLAST database from $REF ..."
cd "$WORK_DIR"

if [ ! -f "$REF" ]; then
  echo "ERROR: Reference file $REF not found in $WORK_DIR. Please copy it there and re-run."
  exit 1
fi

makeblastdb -in "$REF" -dbtype nucl -parse_seqids -out ref_db

###############################################
# PROCESS ALL FASTQ FILES
###############################################
echo "Starting batch processing..."
shopt -s nullglob
FILES=("$SRC_DIR"/*.fastq.gz)

if [ "${#FILES[@]}" -eq 0 ]; then
  echo "No .fastq.gz files found in $SRC_DIR. Exiting."
  exit 0
fi

# Ensure per-run directories exist
mkdir -p "$WORK_DIR"/output "$WORK_DIR"/filtered_results "$WORK_DIR"/summary_counts "$WORK_DIR"/fasta_read_counts "$WORK_DIR"/final_summary

for FILE in "$SRC_DIR"/*.fastq.gz; do

  BASENAME=$(basename "$FILE")
  SAMPLE="${BASENAME%.fastq.gz}"

  echo "========================================"
  echo "Processing sample: $SAMPLE"
  echo "Source: $FILE"
  echo "========================================"

  ###########################################
  # COPY INTO WORK_DIR
  ###########################################
  cp "$FILE" "$WORK_DIR/"
  cd "$WORK_DIR"

  ###########################################
  # DECOMPRESS (keep original .gz with -k)
  ###########################################
  if [ ! -f "$BASENAME" ]; then
    echo "ERROR: copied file $BASENAME not found."
    continue
  fi
  gzip -dk "$BASENAME"

  ###########################################
  # CONVERT FASTQ -> FASTA
  ###########################################
  FASTQ="${SAMPLE}.fastq"
  FASTA="${SAMPLE}.fasta"
  if [ ! -f "$FASTQ" ]; then
    echo "ERROR: expected $FASTQ not found after decompression."
    continue
  fi

  echo "Converting $FASTQ -> $FASTA ..."
  seqtk seq -A "$FASTQ" > "$FASTA"

  ###########################################
  # COUNT FASTA READS
  ###########################################
  FASTA_READS=$(grep -c '^>' "$FASTA" || true)
  echo -e "${SAMPLE}\t${FASTA_READS}" > "fasta_read_counts/${SAMPLE}_fasta_readcount.tsv"
  echo "FASTA reads for $SAMPLE: $FASTA_READS"

  ###########################################
  # RUN BLASTN
  ###########################################
  echo "Running blastn for $SAMPLE ..."
  blastn -task blastn-short \
    -query "$FASTA" \
    -db ref_db \
    -num_threads $(nproc) \
    -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq" \
    -out "output/${SAMPLE}_blast.tsv"

  ###########################################
  # FILTER BLAST RESULTS (>=25 bp, 0 mismatches)
  ###########################################
  awk '$4 >= 25 && $5 == 0' "output/${SAMPLE}_blast.tsv" > "filtered_results/${SAMPLE}_filtered.tsv"
  echo "Filtered results written to filtered_results/${SAMPLE}_filtered.tsv"

  ###########################################
  # SUMMARY COUNT: count occurrences per reference (column 2)
  ###########################################
  awk '{counts[$2]++} END {for (seq in counts) print seq "\t" counts[seq]}' "filtered_results/${SAMPLE}_filtered.tsv" | sort -k2,2nr > "summary_counts/${SAMPLE}_summary.tsv"
  echo "Summary counts written to summary_counts/${SAMPLE}_summary.tsv"

  ###########################################
  # CLEAN UP FASTQ + FASTA to save space
  ###########################################
  rm -f "$FASTQ" "$FASTA" "$BASENAME"

  echo "Completed: $SAMPLE"
done

###############################################
# COMBINE ALL FASTA READCOUNT FILES
###############################################
echo "Combining fasta read counts..."
echo -e "Sample\tFASTA_Reads" > fasta_read_counts/all_fasta_readcounts.tsv
for f in fasta_read_counts/*_fasta_readcount.tsv; do
  cat "$f" >> fasta_read_counts/all_fasta_readcounts.tsv
done


###############################################
# FINAL SUMMARY TABLE:
# Sample | Total_Reads | Reference_ID | Perfect_Matches | Percent | Percent_vs_WT
###############################################
echo "Creating final summary table..."
FINAL="final_summary/all_samples_final_summary.tsv"
echo -e "Sample\tTotal_Reads\tReference_ID\tPerfect_Matches\tPercent\tPercent_vs_WT" > "$FINAL"

# Reference IDs that should use IDH2_WT as WT baseline
IDH2_GROUP=(
  "IDH2_WT"
  "IDH2R172K"
  "neg_ctl_IDH2R172K_AtoG"
  "neg_ctl_IDH2_1"
  "neg_ctl_IDH2_2"
  "neg_ctl_IDH2_3"
  "neg_ctl_IDH2_4"
)

for SUMMARY in summary_counts/*_summary.tsv; do
  SAMPLE=$(basename "$SUMMARY" _summary.tsv)

  # Total reads for sample
  TOTAL_READS=$(awk -v S="$SAMPLE" '$1 == S {print $2}' fasta_read_counts/all_fasta_readcounts.tsv)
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
    echo -e "${SAMPLE}\t${TOTAL_READS}\t${REF}\t${COUNT}\t${PERCENT}\t${PERCENT_VS_WT}" >> "$FINAL"

  done

done

echo "Final summary written to $FINAL"


###############################################
# EXPORT FINAL RESULTS TO WINDOWS DIRECTORY
###############################################
echo "Exporting results to $WIN_OUT_DIR ..."
mkdir -p "$WIN_OUT_DIR"
#cp -r output "$WIN_OUT_DIR/"
#cp -r filtered_results "$WIN_OUT_DIR/"
#cp -r fasta_read_counts/all_fasta_readcounts.tsv "$WIN_OUT_DIR/"
cp -r summary_counts "$WIN_OUT_DIR/"
cp -r final_summary "$WIN_OUT_DIR/"

echo "========================================"
echo "ALL SAMPLES PROCESSED AND EXPORTED"
echo "========================================"
date

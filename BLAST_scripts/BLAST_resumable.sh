#!/bin/bash
set -euo pipefail

###############################################
# USER CONFIG (edit paths if needed)
###############################################
date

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
# DIRECTORIES (ensure exist early)
###############################################
cd "$WORK_DIR"
mkdir -p output filtered_results summary_counts fasta_read_counts final_summary logs

###############################################
# PRE: build BLAST DB (resumable)
###############################################
echo "Checking BLAST database..."
if [ ! -f "ref_db.nsq" ] || [ ! -f "ref_db.nin" ] || [ ! -f "ref_db.nhr" ]; then
  echo "Building BLAST database from $REF ..."
  if [ ! -f "$REF" ]; then
    echo "ERROR: Reference file $REF not found in $WORK_DIR. Please copy it there and re-run."
    exit 1
  fi
  makeblastdb -in "$REF" -dbtype nucl -parse_seqids -out ref_db
else
  echo "BLAST DB already exists. Skipping rebuild."
fi

###############################################
# SAMPLE PROCESSING FUNCTION (resumable)
###############################################
process_sample() {
  local FILE="$1"
  local BASENAME
  BASENAME=$(basename "$FILE")
  local SAMPLE="${BASENAME%.fastq.gz}"

  echo "========================================"
  echo "Processing sample: $SAMPLE"
  echo "Source: $FILE"
  echo "========================================"

  # Per-sample checkpoint marker
  local DONE_MARKER="logs/${SAMPLE}.done"

  # If final summary for this sample already exists, we can consider it fully processed.
  # Alternatively, use the done marker.
  if [ -f "$DONE_MARKER" ]; then
    echo "[SKIP] $SAMPLE already marked done (${DONE_MARKER})."
    return
  fi

  ###########################################
  # COPY INTO WORK_DIR (only if not present)
  ###########################################
  if [ ! -f "$WORK_DIR/$BASENAME" ]; then
    cp -f "$FILE" "$WORK_DIR/"
  else
    echo "[SKIP] $BASENAME already present in WORK_DIR."
  fi

  ###########################################
  # DECOMPRESS (keep original .gz with -k) (resumable)
  ###########################################
  local FASTQ="${SAMPLE}.fastq"
  local FASTA="${SAMPLE}.fasta"

  if [ ! -f "$FASTQ" ]; then
    echo "Decompressing $BASENAME -> $FASTQ ..."
    gzip -dk "$BASENAME"
  else
    echo "[SKIP] $FASTQ already exists."
  fi

  ###########################################
  # CONVERT FASTQ -> FASTA (resumable)
  ###########################################
  if [ ! -f "$FASTA" ]; then
    if [ ! -f "$FASTQ" ]; then
      echo "ERROR: expected $FASTQ not found after decompression."
      return
    fi
    echo "Converting $FASTQ -> $FASTA ..."
    seqtk seq -A "$FASTQ" > "$FASTA"
  else
    echo "[SKIP] $FASTA already exists."
  fi

  ###########################################
  # COUNT FASTA READS (resumable)
  ###########################################
  local READCOUNT_TSV="fasta_read_counts/${SAMPLE}_fasta_readcount.tsv"
  if [ ! -f "$READCOUNT_TSV" ]; then
    if [ ! -f "$FASTA" ]; then
      echo "ERROR: $FASTA not found for read counting."
      return
    fi
    local FASTA_READS
    FASTA_READS=$(grep -c '^>' "$FASTA" || true)
    echo -e "${SAMPLE}\t${FASTA_READS}" > "$READCOUNT_TSV"
    echo "FASTA reads for $SAMPLE: $FASTA_READS"
  else
    echo "[SKIP] Read count TSV already exists: $READCOUNT_TSV"
  fi

  ###########################################
  # RUN BLASTN (resumable)
  ###########################################
  local BLAST_OUT="output/${SAMPLE}_blast.tsv"
  if [ ! -f "$BLAST_OUT" ]; then
    date
    echo "Running blastn for $SAMPLE ..."
    blastn -task blastn-short \
      -query "$FASTA" \
      -db ref_db \
      -num_threads 24 \
      -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qseq sseq" \
      -out "$BLAST_OUT"
  else
    echo "[SKIP] BLAST output exists: $BLAST_OUT"
  fi

  ###########################################
  # FILTER BLAST RESULTS (>=25 bp, 0 mismatches) (resumable)
  ###########################################
  local FILTERED_OUT="filtered_results/${SAMPLE}_filtered.tsv"
  if [ ! -f "$FILTERED_OUT" ]; then
    awk '$4 >= 25 && $5 <= 0' "$BLAST_OUT" > "$FILTERED_OUT"
    echo "Filtered results written to $FILTERED_OUT"
  else
    echo "[SKIP] Filtered output exists: $FILTERED_OUT"
  fi

  ###########################################
  # SUMMARY COUNT per reference (resumable)
  ###########################################
  local SUMMARY_OUT="summary_counts/${SAMPLE}_summary.tsv"
  if [ ! -f "$SUMMARY_OUT" ]; then
    awk '{counts[$2]++} END {for (seq in counts) print seq "\t" counts[seq]}' "$FILTERED_OUT" | sort -k2,2nr > "$SUMMARY_OUT"
    echo "Summary counts written to $SUMMARY_OUT"
  else
    echo "[SKIP] Summary counts exist: $SUMMARY_OUT"
  fi

  ###########################################
  # CLEAN UP FASTQ + FASTA to save space (resumable)
  ###########################################
  # Only remove if BLAST output exists (ensures data was consumed)
  if [ -f "$BLAST_OUT" ]; then
    rm -f "$FASTQ" "$FASTA" "$BASENAME" "$BLAST_OUT" "$FILTERED_OUT"
    echo "Cleaned intermediate files for $SAMPLE."
  fi

  # Mark sample as done
  date +"%Y-%m-%dT%H:%M:%S" > "$DONE_MARKER"
  echo "Completed: $SAMPLE (marker: $DONE_MARKER)"
}

###############################################
# PROCESS ALL FASTQ FILES (resumable batch)
###############################################
echo "Starting batch processing..."
shopt -s nullglob
FILES=("$SRC_DIR"/*.fastq.gz)

if [ "${#FILES[@]}" -eq 0 ]; then
  echo "No .fastq.gz files found in $SRC_DIR. Continuing to aggregate outputs if any exist."
else
  for FILE in "${FILES[@]}"; do
    process_sample "$FILE"
  done
fi

###############################################
# COMBINE ALL FASTA READCOUNT FILES (rebuild)
###############################################
echo "Combining fasta read counts..."
echo -e "Sample\tFASTA_Reads" > "fasta_read_counts/all_fasta_readcounts.tsv.tmp"
for f in fasta_read_counts/*_fasta_readcount.tsv; do
  # Skip the combined file itself if present
  [[ "$f" == "fasta_read_counts/all_fasta_readcounts.tsv" ]] && continue
  cat "$f" >> "fasta_read_counts/all_fasta_readcounts.tsv.tmp"
done
mv "fasta_read_counts/all_fasta_readcounts.tsv.tmp" "fasta_read_counts/all_fasta_readcounts.tsv"
echo "Combined read counts written to fasta_read_counts/all_fasta_readcounts.tsv"

###############################################
# FINAL SUMMARY TABLE (rebuild deterministically)
# Sample | Total_Reads | Reference_ID | Perfect_Matches | Percent | Percent_vs_WT | WT_Baseline
###############################################
date
echo "Creating final summary table..."
FINAL="final_summary/all_samples_final_summary.tsv"
echo -e "Sample\tTotal_Reads\tReference_ID\tPerfect_Matches\tPercent\tPercent_vs_WT\tWT_Baseline" > "$FINAL"

# WT baseline groups
IDH2_GROUP=(
  "IDH2_WT"
  "IDH2R172K"
  "neg_ctl_IDH2R172K_AtoG"
  "neg_ctl_IDH2_1"
  "neg_ctl_IDH2_2"
  "neg_ctl_IDH2_3"
  "neg_ctl_IDH2_4"
)


# Build a map of total reads
declare -A TOTAL_READS_MAP
while IFS=$'\t' read -r SAMPLE READS; do
  [[ "$SAMPLE" == "Sample" ]] && continue
  TOTAL_READS_MAP["$SAMPLE"]="${READS:-0}"
done < "fasta_read_counts/all_fasta_readcounts.tsv"

# Iterate all summaries available
for SUMMARY in summary_counts/*_summary.tsv; do
  SAMPLE=$(basename "$SUMMARY" _summary.tsv)
  TOTAL_READS="${TOTAL_READS_MAP[$SAMPLE]:-0}"

  # Extract WT counts
  IDH1_WT_COUNT=$(awk '$1=="IDH1_WT"{print $2}' "$SUMMARY")
  IDH1_WT_COUNT=${IDH1_WT_COUNT:-0}

  IDH2_WT_COUNT=$(awk '$1=="IDH2_WT"{print $2}' "$SUMMARY")
  IDH2_WT_COUNT=${IDH2_WT_COUNT:-0}

  for REF in "${REFS[@]}"; do
    COUNT=$(awk -v R="$REF" '$1 == R {print $2}' "$SUMMARY")
    COUNT=${COUNT:-0}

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
# EXPORT (resumable, overwrites with latest)
###############################################
echo "Exporting results to $WIN_OUT_DIR ..."
mkdir -p "$WIN_OUT_DIR"
# copy directories/files (overwrite to keep latest)
cp -r output "$WIN_OUT_DIR/"
cp -r filtered_results "$WIN_OUT_DIR/"
cp -r fasta_read_counts/all_fasta_readcounts.tsv "$WIN_OUT_DIR/"
cp -r summary_counts "$WIN_OUT_DIR/"
cp -r final_summary "$WIN_OUT_DIR/"
echo "========================================"
echo "ALL SAMPLES PROCESSED AND EXPORTED"
echo "========================================"
date

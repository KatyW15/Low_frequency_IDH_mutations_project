#!/bin/bash
# Local (non-HPC) OncoKB MAF annotation.
#
# Runs the 27 Oncozoom_panel samples listed in sample_maf_list.txt through
# tools/oncokb-annotator/MafAnnotator.py, using the -q Genomic_Change query
# type (built from the MAF's own Chromosome/Start_Position/End_Position/
# Reference_Allele/Tumor_Seq_Allele2 columns) so variants outside the CDS
# aren't missed.
#
# MafAnnotator.py sends an entire input file as ONE POST request to OncoKB
# (see AnnotatorCore.py's processalterationevents_mixed). OncoKB's server
# returns "too many 500 error responses" for files above roughly ~15,000
# rows -- confirmed by row count: the 4 samples that failed were exactly
# the 4 largest input files (15,743-19,663 rows), and it failed identically
# on retry with lower concurrency, ruling out a rate-limit/load explanation.
# So each sample's MAF is split into CHUNK_SIZE-row pieces here, annotated
# separately, and reassembled -- this is the actual fix, not a workaround
# for flakiness.
#
# One-time setup already done:
#   git clone https://github.com/oncokb/oncokb-annotator tools/oncokb-annotator
#   python3 -m venv tools/oncokb-annotator/.venv
#   tools/oncokb-annotator/.venv/bin/pip install \
#       -r tools/oncokb-annotator/requirements/common.txt \
#       -r tools/oncokb-annotator/requirements/pip3.txt
#   ls maf_files/Oncozoom_panel/*.vep.maf > sample_maf_list.txt
#   python3 scripts/make_oncokb_clinical_file.py   # -> oncokb_clinical_data.txt
#
# Before running, export your token in this shell (do NOT hardcode it here):
#   export ONCOKB_API_TOKEN="<your token>"
#
# Safe to re-run: samples whose output is already complete (same row count
# as the input, minus the header) are skipped. A chunk that fails is
# retried once after a pause before its sample is reported as failed.
#
# To force every sample to be re-annotated regardless of existing output
# (e.g. after changing the clinical/cancer-type file), set FORCE_RERUN=1:
#   FORCE_RERUN=1 bash scripts/local_oncokb_annotate.sh
#
# Run from the project root with: bash scripts/local_oncokb_annotate.sh

set -euo pipefail

: "${ONCOKB_API_TOKEN:?Set ONCOKB_API_TOKEN in your shell before running this script}"

VENV_PY="tools/oncokb-annotator/.venv/bin/python3"
ANNOTATOR="tools/oncokb-annotator/MafAnnotator.py"
CLINICAL_FILE="oncokb_clinical_data.txt"
LIST="sample_maf_list.txt"
OUT_DIR="maf_files/Oncozoom_panel_oncokb"
LOG_DIR="logs"
CHUNK_DIR="oncokb_chunks_tmp"
CHUNK_SIZE=2500
PARALLEL_JOBS=2
MAX_ATTEMPTS=2
RETRY_DELAY_SECONDS=30
FORCE_RERUN="${FORCE_RERUN:-0}"

mkdir -p "$OUT_DIR" "$LOG_DIR" "$CHUNK_DIR"

# Pure correctness check: does out have exactly the rows in expected,
# regardless of FORCE_RERUN. Used both by is_complete (skip decision) and
# by annotate_one (did reassembly actually work) -- those are two
# different questions, so FORCE_RERUN must never affect this one.
row_count_matches() {
  local in="$1" out="$2"
  [[ -f "$out" ]] || return 1
  local in_lines out_lines
  in_lines=$(wc -l < "$in")
  out_lines=$(wc -l < "$out")
  # MafAnnotator drops the leading "#version 2.4" line, so a complete
  # output has exactly one fewer line than the input.
  [[ "$out_lines" -eq "$((in_lines - 1))" ]]
}

# Skip decision only: same as row_count_matches, but FORCE_RERUN always
# says "not complete" so a forced run redoes everything.
is_complete() {
  if [[ "$FORCE_RERUN" == "1" ]]; then
    return 1
  fi
  row_count_matches "$1" "$2"
}

# Splits $1 (a MAF: "#version" line + header + data rows) into
# $3/chunk_0000.maf, chunk_0001.maf, ... of at most $2 data rows each,
# each a standalone valid MAF (version line + header repeated).
split_maf() {
  local in="$1" chunk_size="$2" chunk_dir="$3"
  rm -f "$chunk_dir"/chunk_*.maf
  awk -v chunk_size="$chunk_size" -v dir="$chunk_dir" '
    NR == 1 { version_line = $0; next }
    NR == 2 { header = $0; next }
    {
      chunk_idx = int((NR - 3) / chunk_size)
      fname = sprintf("%s/chunk_%04d.maf", dir, chunk_idx)
      if (fname != prev_fname) {
        print version_line > fname
        print header >> fname
        prev_fname = fname
      }
      print $0 >> fname
    }
  ' "$in"
}

# Annotates one chunk file with retries. Prints nothing to stdout except
# the resulting output path on success.
annotate_chunk() {
  local chunk_in="$1" chunk_out="$2" log="$3"
  local attempt=1
  while (( attempt <= MAX_ATTEMPTS )); do
    if "$VENV_PY" "$ANNOTATOR" \
        -i "$chunk_in" \
        -o "$chunk_out" \
        -c "$CLINICAL_FILE" \
        -b "$ONCOKB_API_TOKEN" \
        -q Genomic_Change \
        -r GRCh38 \
        >> "$log" 2>&1; then
      return 0
    fi
    attempt=$((attempt + 1))
    if (( attempt <= MAX_ATTEMPTS )); then
      echo "Retrying chunk $chunk_in in ${RETRY_DELAY_SECONDS}s (see $log)" >> "$log"
      sleep "$RETRY_DELAY_SECONDS"
    fi
  done
  return 1
}

annotate_one() {
  local in="$1"
  local base out log chunk_dir
  base="$(basename "$in" .maf)"
  out="$OUT_DIR/${base}.oncokb.maf"
  log="$LOG_DIR/${base}.oncokb.log"
  chunk_dir="$CHUNK_DIR/$base"

  if is_complete "$in" "$out"; then
    echo "Already complete, skipping: $in"
    rm -rf "$chunk_dir"
    return 0
  fi

  : > "$log"
  mkdir -p "$chunk_dir"
  echo "Splitting $in into ${CHUNK_SIZE}-row chunks..." >> "$log"
  split_maf "$in" "$CHUNK_SIZE" "$chunk_dir"

  local chunk_outs=()
  local chunk_in chunk_out chunk_name
  for chunk_in in "$chunk_dir"/chunk_*.maf; do
    chunk_name="$(basename "$chunk_in" .maf)"
    chunk_out="$chunk_dir/${chunk_name}.oncokb.maf"
    echo "Annotating $in :: $chunk_name -> $chunk_out"
    if ! annotate_chunk "$chunk_in" "$chunk_out" "$log"; then
      echo "FAILED: $in (chunk $chunk_name, see $log)" >&2
      return 1
    fi
    chunk_outs+=("$chunk_out")
  done

  # Reassemble: header from the first chunk's output, then data rows
  # (i.e. every line after the header) from every chunk in order.
  head -1 "${chunk_outs[0]}" > "$out"
  for chunk_out in "${chunk_outs[@]}"; do
    tail -n +2 "$chunk_out" >> "$out"
  done

  if row_count_matches "$in" "$out"; then
    rm -rf "$chunk_dir"
    return 0
  fi

  echo "FAILED: $in (reassembled output has wrong row count, see $log and $chunk_dir)" >&2
  return 1
}
export -f row_count_matches is_complete split_maf annotate_chunk annotate_one
export VENV_PY ANNOTATOR CLINICAL_FILE OUT_DIR LOG_DIR CHUNK_DIR CHUNK_SIZE ONCOKB_API_TOKEN MAX_ATTEMPTS RETRY_DELAY_SECONDS FORCE_RERUN

xargs -P "$PARALLEL_JOBS" -I{} bash -c 'annotate_one "$@"' _ {} < "$LIST"

echo "Done. Annotated MAFs in $OUT_DIR/, logs in $LOG_DIR/."

#!/bin/bash

###
# usage:
# name.sh blast_final_summary.tsv output_table.tsv
###


INPUT=$1
OUTPUT=$2

awk -F'\t' '
NR==FNR {
    if (($3=="IDH1R132C" || $3=="IDH1R132H" || $3=="IDH2R172K") && $4>=1)
        keep[$1]=1
    next
}
FNR==1 || keep[$1]
' "$INPUT" "$INPUT" > "$OUTPUT"
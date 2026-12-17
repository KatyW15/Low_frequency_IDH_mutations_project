#!/bin/bash

INPUT=$1
OUTPUT=$2
THRESHOLD=${3:-0.01}

if [[ -z "$INPUT" || -z "$OUTPUT" ]]; then
    echo "Usage: bash filter_percent_vs_wt.sh input.tsv output.tsv [threshold]"
    exit 1
fi

awk -F'\t' -v thresh="$THRESHOLD" '
NR==FNR {
    if (FNR==1) next

    if (($3=="IDH1R132C" || $3=="IDH1R132H" || $3=="IDH2R172K") && $6>=thresh)
        keep[$1]=1

    next
}

FNR==1 {
    print > out
    next
}

keep[$1] {
    print > out
    sample_seen[$1]=1
}

END {
    for (s in sample_seen) count++
    print "Number of samples meeting threshold (" thresh "): " count
}
' out="$OUTPUT" "$INPUT" "$INPUT"
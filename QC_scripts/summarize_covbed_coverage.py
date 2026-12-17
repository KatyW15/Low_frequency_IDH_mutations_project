#!/usr/bin/env python3
"""
Summarize per-sample amplicon coverage from samtools covbed output.

USAGE:
module load python
python3 summarize_covbed_coverage.py <folder>
    <folder> — the directory containing the per-sample *_coverage.bed files (e.g. the OUT_DIR from QC_coverage.sbatch). This is the only required argument.
Optional flags:
    -o / --output — output TSV path (default: coverage_summary.tsv)
    --pattern — glob pattern for input files within the folder (default: *.bed)
For my data:
python3 summarize_covbed_coverage.py \
    /scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/report/QC/coverage \
    -o /scratch/alpine/$USER/IDH_mut_analysis/20260505_additional_admira_seq/report/QC/coverage_summary.tsv


Each input .bed file is treated as one sample. Expected columns
(tab-separated, 0-indexed):
    0 chrom
    1 start
    2 end
    3 name
    4 score
    5 info
    6 total_read_bases       <- column 7 (1-indexed)
    ...
   -3 raw_reads              <- appended by QC_coverage.sbatch, same value on every row
   -2 passed_filter_reads    <- appended by QC_coverage.sbatch, same value on every row
   -1 mapped_reads           <- appended by QC_coverage.sbatch, same value on every row

Per-amplicon coverage is computed as:
    coverage = total_read_bases / abs(end - start)

The script then reports, per sample (file), the mean and standard
deviation of that per-amplicon coverage across all regions in the file,
along with the sample's raw read, passed-filter read, and mapped read
counts (read from the trailing columns).
"""

import argparse
import csv
import glob
import os
import statistics
import sys

READ_BASES_COL = 6  # 0-indexed position of column 7
N_READ_COUNT_COLS = 3  # trailing raw_reads, passed_filter_reads, mapped_reads columns


def sample_name_from_path(path):
    return os.path.splitext(os.path.basename(path))[0]


def compute_coverages(path):
    coverages = []
    read_counts = None  # (raw_reads, passed_filter_reads, mapped_reads); same for every row in a sample's file
    with open(path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        for row_num, row in enumerate(reader, start=1):
            if not row or row[0].startswith("#"):
                continue
            if len(row) <= READ_BASES_COL:
                print(
                    f"warning: {path} line {row_num}: expected at least "
                    f"{READ_BASES_COL + 1} columns, got {len(row)} - skipping",
                    file=sys.stderr,
                )
                continue
            try:
                start = int(row[1])
                end = int(row[2])
                read_bases = float(row[READ_BASES_COL])
            except ValueError:
                print(
                    f"warning: {path} line {row_num}: could not parse "
                    "start/end/read_bases - skipping",
                    file=sys.stderr,
                )
                continue

            length = abs(end - start)
            if length == 0:
                print(
                    f"warning: {path} line {row_num}: zero-length region - skipping",
                    file=sys.stderr,
                )
                continue

            coverages.append(read_bases / length)

            if read_counts is None and len(row) >= READ_BASES_COL + 1 + N_READ_COUNT_COLS:
                try:
                    read_counts = tuple(int(float(v)) for v in row[-N_READ_COUNT_COLS:])
                except ValueError:
                    print(
                        f"warning: {path} line {row_num}: could not parse "
                        "raw/passed-filter/mapped read counts - leaving blank",
                        file=sys.stderr,
                    )
    return coverages, read_counts


def main():
    parser = argparse.ArgumentParser(
        description="Summarize per-sample amplicon coverage from samtools covbed output."
    )
    parser.add_argument(
        "folder", help="Folder containing one .bed (covbed output) file per sample"
    )
    parser.add_argument(
        "-o", "--output", default="coverage_summary.tsv",
        help="Output TSV path (default: coverage_summary.tsv)",
    )
    parser.add_argument(
        "--pattern", default="*.bed",
        help="Glob pattern for input files within the folder (default: *.bed)",
    )
    args = parser.parse_args()

    bed_files = sorted(glob.glob(os.path.join(args.folder, args.pattern)))
    if not bed_files:
        sys.exit(f"No files matching {args.pattern!r} found in {args.folder!r}")

    rows = []
    for path in bed_files:
        coverages, read_counts = compute_coverages(path)
        if not coverages:
            print(f"warning: no usable regions in {path} - skipping sample", file=sys.stderr)
            continue

        mean_cov = statistics.mean(coverages)
        stdev_cov = statistics.stdev(coverages) if len(coverages) > 1 else 0.0

        if read_counts is None:
            print(
                f"warning: {path}: no raw/passed-filter/mapped read counts found - leaving blank",
                file=sys.stderr,
            )
            raw_reads, passed_filter_reads, mapped_reads = "", "", ""
        else:
            raw_reads, passed_filter_reads, mapped_reads = read_counts

        rows.append(
            {
                "sample": sample_name_from_path(path),
                "n_amplicons": len(coverages),
                "mean_coverage": mean_cov,
                "stdev_coverage": stdev_cov,
                "raw_reads": raw_reads,
                "passed_filter_reads": passed_filter_reads,
                "mapped_reads": mapped_reads,
            }
        )

    fieldnames = [
        "sample",
        "n_amplicons",
        "mean_coverage",
        "stdev_coverage",
        "raw_reads",
        "passed_filter_reads",
        "mapped_reads",
    ]
    with open(args.output, "w", newline="") as out_fh:
        writer = csv.DictWriter(out_fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            row["mean_coverage"] = f"{row['mean_coverage']:.4f}"
            row["stdev_coverage"] = f"{row['stdev_coverage']:.4f}"
            writer.writerow(row)

    print(f"Wrote summary for {len(rows)} samples to {args.output}")


if __name__ == "__main__":
    main()

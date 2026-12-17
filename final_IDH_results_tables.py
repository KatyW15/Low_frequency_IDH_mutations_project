#!/usr/bin/env python3
"""Build wide IDH hotspot results tables from final_IDH_analysis.slurm output.

Run after every array task of final_IDH_analysis.slurm has finished:

    python3 final_IDH_results_tables.py [FINAL_DIR]

FINAL_DIR defaults to /scratch/alpine/$USER/IDH_mut_analysis/final_IDH_analysis.
Writes two tables to FINAL_DIR/results/, one row per sample:

  IDH_lofreq_results.tsv
      <mutation>_VAF  LoFreq INFO/AF (fraction); 0 if LoFreq made no call
      <mutation>_DP4  LoFreq INFO/DP4 (ref_fwd,ref_rev,alt_fwd,alt_rev); NA if no call
      <mutation>_QUAL LoFreq QUAL (Phred); NA if no call
      other_calls     any LoFreq record at the hotspot bases that is not one of
                      the listed mutations, or whose FILTER is not PASS

  IDH_bcftools_results.tsv
      <mutation>_VAF  alt AD / sum of AD over all alleles at that position
      <mutation>_DP4  ref_fwd,ref_rev,alt_fwd,alt_rev built from FORMAT/ADF and ADR
      Both are NA when the position has no record (no coverage).

Only the Python standard library is used.
"""

import glob
import os
import re
import sys

# label, chrom, 1-based hg38 pos, + strand ref, + strand alt
# (matches IDH_hotspots_hg38_key.tsv)
MUTATIONS = [
    ("IDH1_R132H", "chr2", 208248388, "C", "T"),
    ("IDH1_R132L", "chr2", 208248388, "C", "A"),
    ("IDH1_R132C", "chr2", 208248389, "G", "A"),
    ("IDH1_R132G", "chr2", 208248389, "G", "C"),
    ("IDH1_R132S", "chr2", 208248389, "G", "T"),
    ("IDH2_R140Q", "chr15", 90088702, "C", "T"),
    ("IDH2_R172K", "chr15", 90088606, "C", "T"),
    ("IDH2_R172M", "chr15", 90088606, "C", "A"),
    ("IDH2_R172T", "chr15", 90088606, "C", "G"),
    ("IDH2_R172G", "chr15", 90088607, "T", "C"),
    ("IDH2_R172S_c.516G>C", "chr15", 90088605, "C", "G"),
    ("IDH2_R172S_c.516G>T", "chr15", 90088605, "C", "A"),
]
MUT_KEYS = {(c, p, r, a): label for label, c, p, r, a in MUTATIONS}
HOTSPOT_POSITIONS = {(c, p) for _, c, p, _, _ in MUTATIONS}

# file ID -> sample ID (sample_key.txt and Visceral_angio_separate_analysis/sample_key.txt)
SAMPLE_KEY = {
    "19118XD-17-01": "SCH1", "19118XD-17-02": "SA1", "19118XD-17-03": "SA2",
    "19118XD-17-04": "CA1", "19118XD-17-05": "CA2", "19118XD-17-06": "CA3",
    "19118XD-17-07": "CA4",
    "19118XD-23-01": "CA5", "19118XD-23-02": "CA6", "19118XD-23-03": "LCH1",
    "19118XD-23-04": "CA7", "19118XD-23-05": "CA8", "19118XD-23-06": "CA9",
    "19118XD-23-07": "CA10", "19118XD-23-08": "CA11", "19118XD-23-09": "CA12",
    "19118XD-23-10": "AVM1", "19118XD-23-11": "CA13", "19118XD-23-12": "CA14",
    "19118XD-23-13": "CA15", "19118XD-23-14": "CA16", "19118XD-23-15": "CA17",
    "19118XD-23-16": "VM1", "19118XD-23-17": "CA18", "19118XD-23-18": "CA19",
    "19118XD-23-19": "CA20", "19118XD-23-20": "SCH2",
}
SAMPLE_KEY.update({f"26096XD-01-{i:02d}": f"VA{i}" for i in range(1, 16)})

SUFFIX = "_IDH_hotspots.vcf"


def sample_id_for(file_id):
    """Match a file prefix (e.g. 19118XD-17-01_S1_L001) to its sample ID."""
    for key_id, sample in SAMPLE_KEY.items():
        if re.match(re.escape(key_id) + r"(\D|$)", file_id):
            return sample
    return "NA"


def read_set_labels(final_dir):
    sets = {}
    for path in glob.glob(os.path.join(final_dir, "sample_manifest", "*.tsv")):
        with open(path) as fh:
            next(fh)
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                sets[fields[1]] = fields[0]
    return sets


def vcf_records(path):
    """Yield (chrom, pos, ref, alts, qual, filter, info dict, format dict) per record."""
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            info = {}
            for item in f[7].split(";"):
                k, _, v = item.partition("=")
                info[k] = v
            fmt = dict(zip(f[8].split(":"), f[9].split(":"))) if len(f) > 9 else {}
            yield f[0], int(f[1]), f[3], f[4].split(","), f[5], f[6], info, fmt


def lofreq_row(path):
    row = {}
    for label, *_ in MUTATIONS:
        row[f"{label}_VAF"] = "0"
        row[f"{label}_DP4"] = "NA"
        row[f"{label}_QUAL"] = "NA"
    other = []
    for chrom, pos, ref, alts, qual, flt, info, _ in vcf_records(path):
        for alt in alts:
            label = MUT_KEYS.get((chrom, pos, ref, alt))
            if label is not None:
                row[f"{label}_VAF"] = info.get("AF", "NA")
                row[f"{label}_DP4"] = info.get("DP4", "NA")
                row[f"{label}_QUAL"] = qual
            if label is None or flt not in ("PASS", "."):
                other.append(f"{label or f'{chrom}:{pos}{ref}>{alt}'}"
                             f"(AF={info.get('AF', 'NA')},QUAL={qual},FILTER={flt})")
    row["other_calls"] = ";".join(other)
    return row


def bcftools_row(path):
    row = {}
    for label, *_ in MUTATIONS:
        row[f"{label}_VAF"] = "NA"
        row[f"{label}_DP4"] = "NA"
    sites = {}
    for chrom, pos, ref, alts, _, _, _, fmt in vcf_records(path):
        if (chrom, pos) in HOTSPOT_POSITIONS:
            sites[(chrom, pos)] = (ref, alts, fmt)
    for label, chrom, pos, exp_ref, alt in MUTATIONS:
        if (chrom, pos) not in sites:
            continue
        ref, alts, fmt = sites[(chrom, pos)]
        if ref != exp_ref:
            sys.exit(f"ERROR: {path} has REF {ref} at {chrom}:{pos}, expected {exp_ref}")
        alleles = [ref] + alts
        ad = [int(x) for x in fmt["AD"].split(",")]
        adf = [int(x) for x in fmt["ADF"].split(",")]
        adr = [int(x) for x in fmt["ADR"].split(",")]
        depth = sum(ad)
        if alt in alleles:
            i = alleles.index(alt)
            alt_ad, alt_f, alt_r = ad[i], adf[i], adr[i]
        else:
            alt_ad = alt_f = alt_r = 0
        row[f"{label}_VAF"] = f"{alt_ad / depth:.6g}" if depth else "NA"
        row[f"{label}_DP4"] = f"{adf[0]},{adr[0]},{alt_f},{alt_r}"
    return row


def build_table(vcf_dir, row_fn, sets, out_path, fields=("VAF", "DP4"), extra_cols=()):
    cols = ["sample_id", "file_id", "set"]
    for label, *_ in MUTATIONS:
        cols += [f"{label}_{f}" for f in fields]
    cols += list(extra_cols)

    rows = []
    for path in glob.glob(os.path.join(vcf_dir, "*" + SUFFIX)):
        file_id = os.path.basename(path)[: -len(SUFFIX)]
        row = row_fn(path)
        row.update(sample_id=sample_id_for(file_id), file_id=file_id,
                   set=sets.get(file_id, "NA"))
        rows.append(row)
    rows.sort(key=lambda r: (r["set"], r["file_id"]))

    with open(out_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in rows:
            out.write("\t".join(r[c] for c in cols) + "\n")
    print(f"wrote {len(rows)} samples to {out_path}")


def main():
    final_dir = sys.argv[1] if len(sys.argv) > 1 else \
        f"/scratch/alpine/{os.environ['USER']}/IDH_mut_analysis/final_IDH_analysis"
    out_dir = os.path.join(final_dir, "results")
    os.makedirs(out_dir, exist_ok=True)
    sets = read_set_labels(final_dir)

    build_table(os.path.join(final_dir, "lofreq_out"), lofreq_row, sets,
                os.path.join(out_dir, "IDH_lofreq_results.tsv"),
                fields=("VAF", "DP4", "QUAL"), extra_cols=["other_calls"])
    build_table(os.path.join(final_dir, "bcftools_out"), bcftools_row, sets,
                os.path.join(out_dir, "IDH_bcftools_results.tsv"))


if __name__ == "__main__":
    main()

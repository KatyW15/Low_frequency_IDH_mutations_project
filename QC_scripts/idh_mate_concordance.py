#!/usr/bin/env python3
"""Mate-concordance check at the IDH hotspots from paired-end (unmerged) BAMs.

In CleanPlex amplicon data both mates of a pair read the same PCR copy, so a
balanced strand split only tells you that R1 and R2 agree. This script measures
that directly: for every fragment (read pair) covering a hotspot it compares the
base called by R1 and by R2.

  - Real variants, PCR errors and FFPE damage are in the molecule itself, so
    both mates should show the alt ("concordant alt").
  - Sequencing errors usually appear in only one mate ("alt R1 only" /
    "alt R2 only").

Read-level columns (read_DP, read_AF, DP4, strand_SB) count both mates of a
fragment separately, as LoFreq does. The fragment-level columns count each pair
once.

Requires pysam (and scipy for the Fisher tests).

Usage:
  idh_mate_concordance.py -o out.tsv [--sample-key "Angiosarcoma sample key.csv"] a.bam [b.bam ...]
"""
import argparse
import math
from collections import Counter
from pathlib import Path

import pysam
from scipy.stats import fisher_exact

# hg38, 1-based; IDH1 and IDH2 are both on the minus strand.
# (chrom, pos, ref, alt) -> IDH mutation
VARIANTS = {
    ("chr2", 208248389, "G", "A"): "IDH1 p.R132C",
    ("chr2", 208248388, "C", "T"): "IDH1 p.R132H",
    ("chr2", 208248390, "A", "G"): "IDH1 p.R132= (syn)",
    ("chr15", 90088606, "C", "T"): "IDH2 p.R172K",
    ("chr15", 90088607, "T", "C"): "IDH2 p.R172G",
}

SKIP_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800  # unmapped, secondary, qcfail, dup, supplementary


def phred(p):
    return round(-10 * math.log10(p)) if p > 0 else 999


def bases_at(bam, chrom, pos, min_mapq, proper_only):
    """Yield (query_name, mate, is_reverse, base, qual) for each read aligned at pos (1-based)."""
    pos0 = pos - 1
    skipped_improper = 0
    out = []
    for read in bam.fetch(chrom, pos0, pos0 + 1):
        if read.flag & SKIP_FLAGS or read.mapping_quality < min_mapq:
            continue
        if proper_only and read.is_paired and not read.is_proper_pair:
            skipped_improper += 1
            continue
        for qpos, rpos in read.get_aligned_pairs(matches_only=True):
            if rpos == pos0:
                mate = "R1" if read.is_read1 else "R2" if read.is_read2 else "SE"
                out.append((read.query_name, mate, read.is_reverse,
                            read.query_sequence[qpos], read.query_qualities[qpos]))
                break
            if rpos > pos0:
                break
    return out, skipped_improper


def summarise(reads, ref, alt, min_bq):
    def allele(base, qual):
        if qual < min_bq:
            return "lowq"
        return "ref" if base == ref else "alt" if base == alt else "other"

    dp4 = Counter()      # (allele, strand) -> reads, high-quality bases only
    by_mate = Counter()  # (mate, allele)
    frags = {}
    for name, mate, rev, base, qual in reads:
        a = allele(base, qual)
        if a in ("ref", "alt"):
            dp4[(a, "rev" if rev else "fwd")] += 1
            by_mate[(mate, a)] += 1
        frags.setdefault(name, {})[mate] = a

    f = Counter()
    for mates in frags.values():
        r1, r2 = mates.get("R1"), mates.get("R2")
        if r1 is None or r2 is None:
            single = r1 or r2 or mates.get("SE")
            f[f"single_mate_{single}"] += 1
        elif r1 == r2 and r1 in ("ref", "alt"):
            f[f"concordant_{r1}"] += 1
        elif {r1, r2} == {"ref", "alt"}:
            f["alt_R1_only" if r1 == "alt" else "alt_R2_only"] += 1
        elif "alt" in (r1, r2):
            f["alt_one_mate_other_lowq"] += 1
        else:
            f["other_pairs"] += 1

    rf, rr, af_, ar = dp4[("ref", "fwd")], dp4[("ref", "rev")], dp4[("alt", "fwd")], dp4[("alt", "rev")]
    alt_reads, depth = af_ + ar, rf + rr + af_ + ar
    conc_alt, conc_ref = f["concordant_alt"], f["concordant_ref"]
    disc = f["alt_R1_only"] + f["alt_R2_only"]
    both_mate_frags = conc_alt + conc_ref + disc
    return {
        "read_DP": depth,
        "read_AF": round(alt_reads / depth, 6) if depth else None,
        "DP4": f"{rf},{rr},{af_},{ar}",
        "strand_SB": phred(fisher_exact([[rf, rr], [af_, ar]])[1]) if alt_reads else None,
        "R1_ref": by_mate[("R1", "ref")], "R1_alt": by_mate[("R1", "alt")],
        "R2_ref": by_mate[("R2", "ref")], "R2_alt": by_mate[("R2", "alt")],
        "mate_SB": phred(fisher_exact([[by_mate[("R1", "ref")], by_mate[("R1", "alt")]],
                                       [by_mate[("R2", "ref")], by_mate[("R2", "alt")]]])[1])
                   if alt_reads else None,
        "frags_both_mates": both_mate_frags,
        "concordant_alt": conc_alt,
        "concordant_ref": conc_ref,
        "alt_R1_only": f["alt_R1_only"],
        "alt_R2_only": f["alt_R2_only"],
        "alt_one_mate_other_lowq": f["alt_one_mate_other_lowq"],
        "single_mate_alt": f["single_mate_alt"],
        "single_mate_ref": f["single_mate_ref"],
        # AF counting only fragments where both mates agree on the alt
        "concordant_frag_AF": round(conc_alt / both_mate_frags, 6) if both_mate_frags else None,
        # share of alt-carrying two-mate fragments where the other mate confirms it
        "alt_mate_confirmed": round(conc_alt / (conc_alt + disc), 4) if conc_alt + disc else None,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("bams", nargs="+")
    ap.add_argument("-o", "--out", required=True)
    ap.add_argument("--sample-key", help="CSV with Sample (file ID) and CustomerID (patient ID) columns")
    ap.add_argument("--min-bq", type=int, default=20, help="min base quality to count a base (default 20)")
    ap.add_argument("--min-mapq", type=int, default=1, help="min mapping quality (default 1)")
    ap.add_argument("--include-improper", action="store_true",
                    help="also count reads not in a proper pair (LoFreq skips these by default)")
    args = ap.parse_args()

    patient_ids = {}
    if args.sample_key:
        import csv
        with open(args.sample_key, newline="") as fh:
            patient_ids = {r["Sample"]: r["CustomerID"] for r in csv.DictReader(fh)}

    rows = []
    for bam_path in args.bams:
        file_id = Path(bam_path).name.split("_")[0]
        with pysam.AlignmentFile(bam_path) as bam:
            for (chrom, pos, ref, alt), mutation in VARIANTS.items():
                reads, skipped = bases_at(bam, chrom, pos, args.min_mapq, not args.include_improper)
                row = {
                    "Patient_ID": patient_ids.get(file_id, ""),
                    "File_ID": file_id,
                    "IDH_mutation": mutation,
                    "Locus": f"{chrom}:{pos} {ref}>{alt}",
                }
                row.update(summarise(reads, ref, alt, args.min_bq))
                row["improper_reads_skipped"] = skipped
                rows.append(row)

    with open(args.out, "w") as fh:
        fh.write("\t".join(rows[0]) + "\n")
        for r in rows:
            fh.write("\t".join("" if v is None else str(v) for v in r.values()) + "\n")


if __name__ == "__main__":
    main()

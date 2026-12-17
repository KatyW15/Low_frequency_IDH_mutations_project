#!/usr/bin/env python3
"""Keep only variants with a PolyPhen call of possibly_damaging or
probably_damaging in MAF files, and apply the same filter to the matching VCFs.

PolyPhen is only defined for missense variants, so nonsense, frameshift and
splice-site variants are dropped unless --keep-truncating is given.

The VCFs here are raw LoFreq calls with no consequence annotation, so they
can't be filtered on their own. Instead, each VCF is filtered to the variants
that survive in the corresponding MAF (matched by chrom, position, ref, alt).
MAF and VCF are paired by sample ID, e.g. 19118XD-17-01_S1_L002.

Usage:
    filter_polyphen.py --maf-dir maf_files/Oncozoom_panel \
        --vcf-dir vcf_files/Oncozoom_panel --out-dir filtered

Originals are never modified; filtered copies go to --out-dir.
"""
import argparse
import csv
import re
import sys
from pathlib import Path

KEEP_POLYPHEN = {"possibly_damaging", "probably_damaging"}
# Variant_Classification values kept regardless of PolyPhen with --keep-truncating.
TRUNCATING = {
    "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation",
}


def sample_id(path):
    m = re.match(r"(.+?_S\d+_L\d+)", path.name)
    return m.group(1) if m else path.stem


def norm_chrom(c):
    return c[3:] if c.lower().startswith("chr") else c


def vcf_to_maf_key(chrom, pos, ref, alt):
    """Convert VCF (pos, ref, alt) to MAF-style (start, ref, alt) by trimming
    the shared leading base of indels, as vcf2maf does."""
    pos = int(pos)
    if len(ref) == len(alt) == 1:
        return (norm_chrom(chrom), pos, ref, alt)
    # trim common prefix
    while len(ref) > 0 and len(alt) > 0 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return (norm_chrom(chrom), pos, ref or "-", alt or "-")


def filter_maf(path, out_path, keep_truncating):
    kept_keys = set()
    n_in = n_out = 0
    with open(path, newline="") as fin, open(out_path, "w", newline="") as fout:
        header_cols = None
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            if header_cols is None:
                header_cols = line.rstrip("\n").split("\t")
                idx = {c: i for i, c in enumerate(header_cols)}
                fout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            n_in += 1
            # values look like "probably_damaging" or "probably_damaging(0.99)"
            pp = f[idx["PolyPhen"]].split("(")[0]
            keep = pp in KEEP_POLYPHEN or (
                keep_truncating and f[idx["Variant_Classification"]] in TRUNCATING)
            if not keep:
                continue
            n_out += 1
            fout.write(line)
            kept_keys.add((
                norm_chrom(f[idx["Chromosome"]]),
                int(f[idx["Start_Position"]]),
                f[idx["Reference_Allele"]],
                f[idx["Tumor_Seq_Allele2"]],
            ))
    return kept_keys, n_in, n_out


def filter_vcf(path, out_path, kept_keys):
    n_in = n_out = 0
    with open(path) as fin, open(out_path, "w") as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            f = line.rstrip("\n").split("\t")
            for alt in f[4].split(","):
                n_in += 1
                if vcf_to_maf_key(f[0], f[1], f[3], alt) in kept_keys:
                    fout.write(line)
                    n_out += 1
                    break
    return n_in, n_out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--maf-dir", required=True, type=Path)
    ap.add_argument("--vcf-dir", type=Path, help="optional; VCFs to filter by MAF")
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--keep-truncating", action="store_true",
                    help="also keep nonsense/frameshift/splice-site/start-loss/"
                         "nonstop variants, which have no PolyPhen call")
    args = ap.parse_args()

    maf_out = args.out_dir / "maf"
    maf_out.mkdir(parents=True, exist_ok=True)
    vcf_out = args.out_dir / "vcf"
    if args.vcf_dir:
        vcf_out.mkdir(parents=True, exist_ok=True)
        vcfs = {}
        for v in args.vcf_dir.glob("*.vcf"):
            vcfs.setdefault(sample_id(v), []).append(v)

    print(f"Keeping PolyPhen: {', '.join(sorted(KEEP_POLYPHEN))}"
          + (" + truncating variants" if args.keep_truncating else ""))
    for maf in sorted(args.maf_dir.glob("*.maf")):
        sid = sample_id(maf)
        keys, n_in, n_out = filter_maf(maf, maf_out / maf.name, args.keep_truncating)
        msg = f"{sid}: MAF {n_in} -> {n_out}"
        if args.vcf_dir:
            for v in vcfs.get(sid, []):
                vi, vo = filter_vcf(v, vcf_out / v.name, keys)
                msg += f" | {v.name} {vi} -> {vo}"
            if sid not in vcfs:
                msg += " | no matching VCF"
        print(msg)


if __name__ == "__main__":
    sys.exit(main())

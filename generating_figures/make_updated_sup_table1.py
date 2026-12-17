#!/usr/bin/env python3
"""Rebuild Supplemental Table S1 (Supplemental_JCI.pdf) with LoFreq and bcftools
results from the final merged-read IDH hotspot run (final_IDH_lofreq_results.tsv,
final_IDH_bcftools_results.tsv).

- BDA-PCR and BLAST columns are copied from the published table unchanged.
- IDH1/2 VAF is the sum over R132C, R132H and R172K of the NGS VAF, or the Lofreq VAF
  when NGS is "No" (never both for one mutation).
- VAF thresholds are applied to the VAF rounded to 2 decimals in % (as displayed).
- The three NGS columns (IDH1 R132C, IDH1 R132H, IDH2 R172K) are replaced with the
  bcftools mpileup VAF: "Yes (VAF%)" if VAF >= NGS_MIN_VAF, otherwise "No".
- The three Lofreq columns are replaced with the final run: "Yes (VAF%)" if LoFreq
  called it with VAF >= LOFREQ_MIN_VAF, otherwise "No".
- Additional Mutations for the VA samples is replaced with VA_ADDITIONAL.
- "Other IDH mutations (Lofreq)" lists every other non-synonymous LoFreq call at the hotspot bases
  with VAF >= LOFREQ_MIN_VAF, VAF in %.
- LoFreq calls (Lofreq columns and Other IDH mutations (Lofreq)) with QUAL < LOW_QUAL
  are shown in red text.
- "Other IDH mutations (bcftools)" lists every other target allele with bcftools
  VAF >= NGS_MIN_VAF, VAF in %.

Writes the sheet "final_updated_sup_table_1" in final_IDH_results_combined.xlsx,
plus an "IDH_hotspots_hg38_key" tab from IDH_hotspots_hg38_key.tsv.
Run from the project root: python3 scripts/generating_figures/make_updated_sup_table1.py
"""

import csv
import re

import openpyxl
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Border, Font, Side

LOFREQ_TSV = "final_IDH_lofreq_results.tsv"
BCFTOOLS_TSV = "final_IDH_bcftools_results.tsv"
KEY_TSV = "IDH_hotspots_hg38_key.tsv"
KEY_SHEET = "IDH_hotspots_hg38_key"
NGS_MIN_VAF = 0.0017  # bcftools VAF (fraction) needed for an NGS "Yes"
LOFREQ_MIN_VAF = 0.0017  # LoFreq VAF (fraction) needed to report a call
LOW_QUAL = 30  # LoFreq calls with QUAL below this are shown in red
RED = "C00000"
OUT_XLSX = "final_IDH_results_combined.xlsx"
OUT_SHEET = "final_updated_sup_table_1"

# Published Table S1. Each mutation block is (NGS, BDA-PCR, Lofreq, BLAST).
NO4 = ("No", "No", "No", "No")
NO_D = ("No", "-", "No", "No")
NS = ("-", "No", "-", "-")
PUBLISHED = [
    # case, diagnosis, age/gender, location, R132C, R132H, R172K, IDH1/2 VAF, additional
    (1, "CA1", "67/M", "Scalp", ("Yes (0.64)", "Yes", "Yes (0.63)", "Yes"), ("Yes (0.35)", "Yes", "Yes (0.35)", "Yes"), ("No", "-", "Yes (0.15)", "Yes"), "0.99", "moderate"),
    (2, "CA2", "82/F", "Nose", ("Yes (0.24)", "Yes", "No", "Yes"), ("Yes (0.31)", "Yes", "Yes (0.31)", "Yes"), NO_D, "0.55", "high"),
    (3, "CA3", "80/M", "Neck", NO_D, NO_D, NO_D, "-", "high"),
    (4, "CA4", "83/M", "Scalp", NO4, ("Yes (0.42)", "Yes", "Yes (0.42)", "Yes"), NO_D, "0.42", "high"),
    (5, "CA5", "83/F", "Scalp", ("Yes (0.17)", "Yes", "No", "Yes"), ("No", "Yes", "No", "Yes"), ("No", "-", "No", "-"), "0.17", "high"),
    (6, "CA6", "85/F", "Nose", ("Yes (0.23)", "Yes", "No", "Yes"), ("Yes (0.23)", "Yes", "No", "Yes"), NO_D, "0.46", "moderate"),
    (7, "CA7", "89/F", "Eyebrow", NO_D, NO_D, NO_D, "-", "TP53 X187splice; PIK3CA p.H1047R; MAP2K1 p.E203K; moderate"),
    (8, "CA8", "82/M", "Scalp", NO_D, NO_D, NO_D, "-", "moderate"),
    (9, "CA9", "80/M", "Cheek", NO_D, NO_D, NO_D, "-", "moderate"),
    (10, "CA10", "80/M", "Scalp", NO_D, NO_D, NO_D, "-", "low"),
    (11, "CA11", "69/M", "Forehead", ("No", "i.s.", "No", "No"), ("No", "i.s.", "No", "No"), ("Yes", "i.s.", "Yes (0.16)", "Yes"), "-", "moderate"),
    (12, "CA12", "79/F", "Forehead", ("No", "i.s.", "No", "No"), ("No", "i.s.", "No", "No"), ("Yes (0.73)", "No", "Yes (0.72)", "Yes"), "-", "low"),
    (13, "CA13", "42/F", "Scalp", ("Yes", "i.s.", "No", "Yes"), ("No", "i.s.", "No", "No"), ("No", "i.s.", "No", "No"), "-", "moderate"),
    (14, "CA14", "71/M", "Forehead", ("No", "i.s.", "No", "No"), ("Yes (0.42)", "i.s.", "Yes (0.41)", "Yes"), ("No", "i.s.", "No", "No"), "-", "low"),
    (15, "CA15", "90/F", "Cheek", ("Yes (0.33)", "Yes", "No", "Yes"), NO4, ("Yes (0.21)", "No", "Yes (0.21)", "No"), "0.33", "low"),
    (16, "CA16", "100/M", "Scalp", ("No", "Yes", "No", "No"), ("Yes (0.21)", "Yes", "No", "No"), NO4, "0.21", "moderate"),
    (17, "CA17", "81/F", "Cheek", ("Yes (0.23)", "Yes", "No", "Yes"), ("Yes (0.24)", "Yes", "No", "Yes"), ("Yes (0.26)", "Yes", "Yes (0.26)", "Yes"), "0.77", "low"),
    (18, "CA18", "86/M", "Eyebrow", ("Yes (0.60)", "Yes", "Yes (0.60)", "Yes"), ("Yes (0.40)", "Yes", "Yes (0.40)", "Yes"), ("Yes (0.28)", "Yes", "Yes (0.27)", "Yes"), "1.28", "high"),
    (19, "CA19", "85/M", "Scalp", ("Yes (0.41)", "Yes", "No", "Yes"), ("No", "Yes", "No", "Yes"), ("Yes (0.26)", "Yes", "Yes (0.26)", "Yes"), "0.67", "HRAS p.Q61L; high"),
    (20, "CA20", "81/M", "Scalp", ("Yes (0.33)", "Yes", "No", "Yes"), ("No", "Yes", "No", "Yes"), ("No", "Yes", "No", "Yes"), "0.33", "high"),
    (21, "SA1", "80/F", "Spleen", ("Yes (0.52)", "Yes", "Yes (0.52)", "Yes"), NO4, NO_D, "0.52", "moderate"),
    (22, "SA2", "48/F", "Spleen", NO4, ("Yes (0.19)", "Yes", "No", "Yes"), NO_D, "0.19", "high"),
    (23, "VA1", "50/F", "Lung", ("Yes (0.29)", "Yes", "No", "Yes"), ("Yes (0.21)", "Yes", "No", "Yes"), NO_D, "0.5", "NRAS p.Q61R; NRAS p.G12D; CTNNB1 p.S45F; EGFR p.T790M; GNAS p.R201C"),
    (24, "VA2", "29/M", "Seminal Vesicle", ("Yes (0.22)", "No", "No", "Yes"), ("Yes (0.31)", "No", "No", "Yes"), ("Yes (0.35)", "No", "Yes (0.35)", "Yes"), "-", "IDH2 p.R172K; GNAS p.R201C"),
    (25, "VA3", "78/M", "Adrenal Gland", ("Yes (0.27)", "No", "No", "Yes"), ("Yes (0.29)", "No", "No", "Yes"), ("Yes (0.26)", "No", "Yes (0.26)", "Yes"), "-", "NRAS p.Q61R; MAP2K1 p.E203K; IDH2 p.R172K; SMAD4 p.R361H; GNAS p.R201H"),
    (26, "VA4", "66/M", "Lung", ("Yes (0.34)", "No", "No", "Yes"), ("Yes (0.34)", "No", "No", "Yes"), ("Yes (0.29)", "Yes (R172G)", "Yes (0.29)", "Yes"), "0.29", "CTNNB1 p.S45F; IDH2 p.R172K; SMAD4 p.R361H; GNAS p.R201C"),
    (27, "VA5", "42/M", "Liver", ("Yes (0.27)", "No", "No", "Yes"), ("Yes (0.19)", "Yes", "No", "Yes"), ("Yes (0.18)", "Yes (R172G)", "No", "Yes"), "0.37", "EGFR p.T790M; SMAD4 p.R361C; GNAS p.R201H"),
    (28, "VA6", "36/M", "Bladder", ("Yes (0.24)", "Yes", "No", "Yes"), NO4, NO_D, "0.24", "-"),
    (29, "VA7", "78/M", "Lung", ("Yes (0.18)", "No", "No", "Yes"), ("Yes (0.17)", "Yes", "No", "Yes"), NO_D, "0.17", "ALK p.R1275Q; TP53 X187_splice; SMAD4 p.R361C; SMAD4 p.R361H; GNAS p.R201H"),
    (30, "VA8", "65/F", "Small Bowel", NO4, NO4, ("Yes (0.20)", "No", "No", "Yes"), "-", "TP53 X187_splice"),
    (31, "VA9", "57/M", "Liver", ("Yes (0.18)", "No", "No", "Yes"), NO4, NO_D, "-", "-"),
    (32, "VA10", "45/F", "Lung", ("Yes (0.18)", "Yes", "No", "Yes"), NO4, NO_D, "0.18", "GNAS p.R201H"),
    (33, "VA11", "42/F", "Fallopian tube", NO4, NO4, NO_D, "-", "KRAS p.G12C; GNAS p.R201C"),
    (34, "VA12", "64/F", "Kidney", NO4, NO4, NO_D, "-", "-"),
    (35, "VA13", "73/M", "Soft Tissue", ("Yes (0.26)", "No", "No", "Yes"), ("Yes (0.31)", "Yes", "No", "Yes"), ("Yes (0.17)", "No", "No", "Yes"), "0.48", "CTNNB1 p.S45F; SMAD4 p.R361C; GNAS p.R201C"),
    (36, "VA14", "66/F", "Liver", NO4, NO4, NO_D, "-", "PIK3CA p.E545K; GNAS p.R201H"),
    (37, "VA15", "78/F", "Liver", NO4, ("Yes (0.34)", "Yes", "No", "Yes"), NO_D, "0.34", "GNAS p.R201C"),
    (38, "SCH1", "35/F", "Hand", ("Yes (14.90)", "Yes", "Yes (14.90)", "Yes"), NO4, ("Yes", "No", "Yes (0.38)", "Yes"), "14.90", "KRAS p.D33N"),
    (39, "SCH2", "34/F", "Hand", ("Yes (25.30)", "Yes", "Yes (25.30)", "Yes"), ("Yes", "No", "No", "No"), NO_D, "25.30", "-"),
    (40, "LCH", "44/F", "Chest", NO4, NO4, NO4, "-", "-"),
    (41, "AVM", "38/M", "Lip", NO4, NO4, NO4, "-", "MAP2K1 p.K57N"),
    (42, "VM", "65/M", "Lip", ("No", "No", "No", "Yes"), ("No", "No", "No", "Yes"), ("Yes (0.24)", "No", "Yes (0.24)", "Yes"), "-", "PIK3CA p.H1047R"),
    (43, "CHA1", "43/F", "Thigh", NS, NS, ("-", "i.s.", "-", "-"), "-", "-"),
    (44, "CHA2a", "47/F", "Lower chest", NS, NS, NS, "-", "-"),
    ("", "CHA2b", "", "Lower abdomen", NS, NS, NS, "-", "-"),
    (45, "KS1a", "95/F", "Medial foot", NS, NS, NS, "-", "-"),
    ("", "KS1b", "", "Dorsal hand", NS, NS, NS, "-", "-"),
    (46, "VL1", "72/F", "Lip", NS, NS, NS, "-", "-"),
    (47, "VL2", "69/F", "Eyelid", NS, NS, ("-", "i.s.", "-", "-"), "-", "-"),
]

# replaces the published Additional Mutations for VA1-15 (any VA not listed -> "-")
VA_ADDITIONAL = {"VA11": "KRAS p.G12C (69.7%)", "VA14": "PIK3CA p.E545K (3.1%)"}

# table name -> sample_id in the results file, where they differ
RESULTS_NAME = {"LCH": "LCH1", "AVM": "AVM1", "VM": "VM1"}

MAIN = [("IDH1 R132C", "IDH1_R132C"), ("IDH1 R132H", "IDH1_R132H"), ("IDH2 R172K", "IDH2_R172K")]
OTHER = [
    ("IDH1 R132L", "IDH1_R132L"), ("IDH1 R132G", "IDH1_R132G"), ("IDH1 R132S", "IDH1_R132S"),
    ("IDH2 R140Q", "IDH2_R140Q"), ("IDH2 R172M", "IDH2_R172M"), ("IDH2 R172T", "IDH2_R172T"),
    ("IDH2 R172G", "IDH2_R172G"), ("IDH2 R172S (c.516G>C)", "IDH2_R172S_c.516G>C"),
    ("IDH2 R172S (c.516G>T)", "IDH2_R172S_c.516G>T"),
]
# LoFreq calls at the hotspot bases that aren't in the target list (other_calls column)
OTHER_CALL_NAMES = {"chr15:90088605C>T": "IDH2 R172R (c.516G>A, synonymous)"}


def pct(af):
    return f"{float(af) * 100:.2f}"


def passes(af, min_vaf):
    """Threshold on the VAF rounded to 2 decimals in %, as displayed."""
    return float(pct(af)) >= round(min_vaf * 100, 2)


def lofreq_cell(af):
    if af in ("0", "NA", ""):
        return "No"
    return f"Yes ({pct(af)})" if passes(af, LOFREQ_MIN_VAF) else "No"


def ngs_cell(af):
    if af in ("NA", ""):
        return "No"
    return f"Yes ({pct(af)})" if passes(af, NGS_MIN_VAF) else "No"


def vaf_sum(blocks):
    """Sum of the per-mutation VAF: NGS value, else Lofreq value (never both)."""
    vafs = []
    for block in blocks:
        ngs, lofreq = block[0], block[2]
        call = ngs if ngs.startswith("Yes (") else lofreq if lofreq.startswith("Yes (") else None
        if call:
            vafs.append(call[5:-1])
    if not vafs:
        return "-"
    return float(vafs[0]) if len(vafs) == 1 else "=" + "+".join(vafs)


def bcftools_other_mutations(b):
    out = [f"{name} ({pct(b[col + '_VAF'])})" for name, col in OTHER
           if b[col + "_VAF"] not in ("NA", "") and passes(b[col + "_VAF"], NGS_MIN_VAF)]
    return "; ".join(out) if out else "-"


def low_qual(q):
    return q not in ("NA", "", None) and float(q) < LOW_QUAL


def other_mutations(r):
    """Other LoFreq calls as rich text; calls with QUAL < LOW_QUAL in red."""
    out = [(f"{name} ({pct(r[col + '_VAF'])})", r[col + "_QUAL"]) for name, col in OTHER
           if r[col + "_VAF"] not in ("0", "NA", "") and passes(r[col + "_VAF"], LOFREQ_MIN_VAF)]
    for call in filter(None, r["other_calls"].split(";")):
        m = re.match(r"(.+?)\(AF=([\d.e-]+),QUAL=([^,]*),FILTER=([^)]*)\)", call)
        if not passes(m.group(2), LOFREQ_MIN_VAF):
            continue
        name = OTHER_CALL_NAMES.get(m.group(1), m.group(1).replace("_", " "))
        if "synonymous" in name:
            continue
        flt = "" if m.group(4) == "PASS" else f", FILTER {m.group(4)}"
        out.append((f"{name} ({pct(m.group(2))}{flt})", m.group(3)))
    if not out:
        return "-"
    if not any(low_qual(q) for _, q in out):
        return "; ".join(t for t, _ in out)
    parts = []
    for i, (text, q) in enumerate(out):
        if i:
            parts.append("; ")
        parts.append(TextBlock(InlineFont(color=RED), text) if low_qual(q) else text)
    return CellRichText(*parts)


def main():
    with open(LOFREQ_TSV) as fh:
        lofreq = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(BCFTOOLS_TSV) as fh:
        bcftools = {r["sample_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    wb = openpyxl.load_workbook(OUT_XLSX)
    if OUT_SHEET in wb.sheetnames:
        del wb[OUT_SHEET]
    ws = wb.create_sheet(OUT_SHEET, 0)

    bold = Font(bold=True)
    center = Alignment(horizontal="center", vertical="center", wrap_text=True)
    wrap = Alignment(vertical="center", wrap_text=True)
    thin = Side(style="thin")

    ws.cell(1, 1, "Supplemental Table S1. Detailed summary of IDH1 and IDH2 mutations in "
                  "angiosarcoma and other vascular tumors (NGS and Lofreq updated: final merged-read run)").font = bold
    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=20)

    # two-row header
    for col, label in enumerate(["Case", "Diagnosis", "Age/ Gender", "Location"], 1):
        ws.cell(2, col, label)
        ws.merge_cells(start_row=2, start_column=col, end_row=3, end_column=col)
    for i, (name, _) in enumerate(MAIN):
        start = 5 + 4 * i
        ws.cell(2, start, name)
        ws.merge_cells(start_row=2, start_column=start, end_row=2, end_column=start + 3)
        for j, sub in enumerate(["NGS", "BDA-PCR", "Lofreq", "BLAST"]):
            ws.cell(3, start + j, sub)
    for col, label in [(17, "IDH1/2 VAF (%)"), (18, "Additional Mutations; Tumor Cellularity (low, moderate, high)"),
                       (19, f"Other IDH mutations (Lofreq VAF % \u2265 {LOFREQ_MIN_VAF * 100:g}%)"),
                       (20, f"Other IDH mutations (bcftools VAF % \u2265 {NGS_MIN_VAF * 100:g}%)")]:
        ws.cell(2, col, label)
        ws.merge_cells(start_row=2, start_column=col, end_row=3, end_column=col)
    for row in ws.iter_rows(min_row=2, max_row=3):
        for c in row:
            c.font, c.alignment, c.border = bold, center, Border(bottom=thin)

    for i, (case, diag, age, loc, r132c, r132h, r172k, vaf, add) in enumerate(PUBLISHED):
        excel_row = 4 + i
        name = RESULTS_NAME.get(diag, diag)
        r, b = lofreq.get(name), bcftools.get(name)
        blocks = [list(r132c), list(r132h), list(r172k)]
        red_cols = []
        for k, (_, col) in enumerate(MAIN):
            # (index in block, new value) for NGS (bcftools) and Lofreq
            for j, new in ((0, ngs_cell(b[col + "_VAF"]) if b else None),
                           (2, lofreq_cell(r[col + "_VAF"]) if r else None)):
                if new is None:
                    continue
                if j == 2 and new != "No" and low_qual(r[col + "_QUAL"]):
                    red_cols.append(5 + 4 * k + j)
                blocks[k][j] = new
        other = other_mutations(r) if r is not None else "-"
        other_bcf = bcftools_other_mutations(b) if b is not None else "-"
        if diag.startswith("VA"):
            add = VA_ADDITIONAL.get(diag, "-")

        values = [case, diag, age, loc, *blocks[0], *blocks[1], *blocks[2], vaf_sum(blocks), add, other, other_bcf]
        for col, v in enumerate(values, 1):
            c = ws.cell(excel_row, col, v)
            c.alignment = wrap if col in (18, 19, 20) else center
        ws.cell(excel_row, 17).number_format = "0.00"
        for col in red_cols:
            ws.cell(excel_row, col).font = Font(color=RED)

    foot = 4 + len(PUBLISHED) + 1
    notes = [
        "'-' BDA-PCR was not completed; 'i.s.' insufficient sample for BDA-PCR; 'CA' cutaneous angiosarcoma; "
        "'SA' splenic angiosarcoma; 'VA' visceral angiosarcoma; 'SCH' spindle cell hemangioma; 'LCH' lobular "
        "capillary hemangioma; 'AVM' arteriovenous malformation; 'VM' venous malformation; 'CHA' cherry angioma; "
        "'KS' Kaposi sarcoma; 'LA' lymphangioma; 'VL' venous lake; 'IDH1/2 VAF' - sum of the R132C, R132H and "
        "R172K VAF, using the NGS VAF, or the Lofreq VAF when NGS is 'No' (not both for the same mutation).",
        "NGS, Lofreq and Other IDH mutations: final run (fastp-merged reads only, bowtie2, regions = 6 IDH hotspot "
        f"bases in IDH_hotspots_hg38.bed). NGS = bcftools mpileup alt allele fraction, 'Yes' if >= {NGS_MIN_VAF * 100:g}%. "
        f"Lofreq = LoFreq call, default filter, -a 0.05, 'Yes' if VAF >= {LOFREQ_MIN_VAF * 100:g}%. VAF in %, thresholds applied to the VAF rounded "
        "to 2 decimals. Synonymous calls omitted. VA additional mutations updated; BDA-PCR and BLAST as published.",
        f"Red text: LoFreq call with QUAL < {LOW_QUAL}.",
    ]
    for k, note in enumerate(notes):
        ws.cell(foot + k, 1, note).alignment = wrap
        ws.merge_cells(start_row=foot + k, start_column=1, end_row=foot + k, end_column=20)
        ws.row_dimensions[foot + k].height = 45 if k < 2 else 18
    ws.cell(foot + 2, 1).font = Font(color=RED)

    widths = {1: 6, 2: 10, 3: 9, 4: 14, 17: 10, 18: 38, 19: 42, 20: 42}
    for col in range(1, 21):
        ws.column_dimensions[openpyxl.utils.get_column_letter(col)].width = widths.get(col, 11)
    ws.freeze_panes = "E4"

    # hotspot coordinate key as its own tab
    if KEY_SHEET in wb.sheetnames:
        del wb[KEY_SHEET]
    ks = wb.create_sheet(KEY_SHEET)
    with open(KEY_TSV) as fh:
        for row in csv.reader(fh, delimiter="\t"):
            ks.append([int(v) if v.isdigit() else v for v in row])
    for c in ks[1]:
        c.font = bold
    for col, width in zip("ABCDEFG", (7, 22, 7, 16, 11, 15, 15)):
        ks.column_dimensions[col].width = width

    wb.save(OUT_XLSX)
    print(f"wrote {len(PUBLISHED)} rows to {OUT_XLSX} [{OUT_SHEET}]")


if __name__ == "__main__":
    main()

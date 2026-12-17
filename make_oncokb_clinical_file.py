#!/usr/bin/env python3
"""Build the OncoKB clinical file (SAMPLE_ID -> ONCOTREE_CODE) for MafAnnotator's -c flag.

Reads diagnoses from "Angiosarcoma sample key.csv" (read-only, never modified)
and Tumor_Sample_Barcode values from the Oncozoom_panel MAF filenames, and
writes oncokb_clinical_data.txt.

OncoTree code lookup (from https://oncotree.mskcc.org):
  Cutaneous angiosarcoma, Splenic angiosarcoma -> ANGS (Angiosarcoma)
  Spindle cell hemangioma, Lobular capillary hemangioma -> HEMA (Hemangioma)
  Arteriovenous malformation, Venous malformation -> no OncoTree code (not a
    neoplasm); these samples are left out of the clinical file so
    MafAnnotator runs them without a cancer type, same as before.
"""
import csv
import glob
import os
import re

SAMPLE_KEY_CSV = "Angiosarcoma sample key.csv"
MAF_DIR = "maf_files/Oncozoom_panel"
OUTPUT_FILE = "oncokb_clinical_data.txt"

DIAGNOSIS_TO_ONCOTREE = {
    "Cutaneous angiosarcoma": "ANGS",
    "Splenic angiosarcoma": "ANGS",
    "Spindle cell hemangioma": "HEMA",
    "Lobular capillary hemangioma": "HEMA",
    # Not neoplasms -- no OncoTree code available:
    "Arteriovenous malformation": None,
    "Venous malformation": None,
}

BARCODE_SUFFIX_RE = re.compile(r"_S\d+_L\d+$")


def load_sample_to_diagnosis():
    sample_to_diagnosis = {}
    with open(SAMPLE_KEY_CSV, newline="") as f:
        for row in csv.DictReader(f):
            sample = row["Sample"].strip()
            diagnosis = row["Diagnosis"].strip()
            sample_to_diagnosis[sample] = diagnosis
    return sample_to_diagnosis


def main():
    sample_to_diagnosis = load_sample_to_diagnosis()

    rows = []
    skipped = []
    for maf_path in sorted(glob.glob(os.path.join(MAF_DIR, "*.vep.maf"))):
        barcode = os.path.basename(maf_path)[: -len(".vep.maf")]
        sample = BARCODE_SUFFIX_RE.sub("", barcode)

        diagnosis = sample_to_diagnosis.get(sample)
        if diagnosis is None:
            skipped.append((barcode, "sample not found in sample key CSV"))
            continue

        oncotree_code = DIAGNOSIS_TO_ONCOTREE.get(diagnosis)
        if oncotree_code is None:
            skipped.append((barcode, f'no OncoTree code for "{diagnosis}"'))
            continue

        rows.append((barcode, oncotree_code))

    with open(OUTPUT_FILE, "w") as f:
        f.write("SAMPLE_ID\tONCOTREE_CODE\n")
        for barcode, oncotree_code in rows:
            f.write(f"{barcode}\t{oncotree_code}\n")

    print(f"Wrote {len(rows)} sample(s) to {OUTPUT_FILE}")
    for barcode, reason in skipped:
        print(f"  skipped {barcode}: {reason}")


if __name__ == "__main__":
    main()

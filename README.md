# Low-frequency IDH1/IDH2 hotspot mutations in angiosarcoma

Analysis code for detecting low-VAF IDH1 R132 and IDH2 R140/R172 hotspot mutations in
targeted amplicon sequencing (OncoZoom / CleanPlex panel) of angiosarcomas and other
vascular tumors, with independent confirmation by read-level BLAST and a set of
background-error and QC analyses.

> **Citation:** _add the paper reference / DOI here once available._

## Contents

```
.
├── final_IDH_analysis.slurm        # MAIN SCRIPT final IDH hotspot calling script
├── final_IDH_results_tables.py     # builds the final per-sample results tables
├── local_oncokb_annotate.sh        # OncoKB annotation of panel MAFs
├── make_oncokb_clinical_file.py    # generates OncoTree code file for using OncoKB
├── lookup_mutation_vaf.R           # coordinates + VAF for a list of protein changes
├── mutation_coordinates_lookup.md  # find genomic coordinates for extra driver hotspots
├── BLAST_scripts/                  # Alternative methodology: uses BLAST to look for IDH mutant reads
├── QC_scripts/                     # FastQC, coverage, PolyPhen filter, mate concordance
├── generating_figures/             # report figures, SBS96 profiles, sequence logos, Table S1
└── troubleshooting/                # testing and comparisons with collaborator results
```

## Workflow overview

The main script of this repository is `final_IDH_analysis.slurm` which runs mapping (bowtie2) through LoFreq and bcftools mpileup to identify low frequency IDH mutations. All other scripts are accessory scripts that are modular and add additional functions.

```
FASTQ (Admira Cleanplex oncozoom amplicon seq)
  │
  ├─► initial QC (FastQC)
  │
  ├─► final_IDH_analysis.slurm → final_IDH_results_tables.py
  │     merged reads only, LoFreq + bcftools at the IDH hotspot bases only
  │          └─► generating_figures/make_updated_sup_table1.py  (Supplemental Table S1)
  │
  ├─► optional post alignment QC: QC_scripts/idh_paired_realign.slurm → idh_mate_concordance.py
  │     unmerged paired-end realignment; checks whether R1 and R2 agree at each hotspot
  │
  └─► BLAST_scripts/ (Step1 → Step2 → Step3)
        exact-match counts of mutant vs wild-type 37-mer sequences in raw reads
```

## Requirements

Tools: fastp, bowtie2, samtools, bcftools, LoFreq, bam-readcount,
vcf2maf + VEP (GRCh38 cache), FastQC, BLAST+ (`blastn`, `makeblastdb`), GNU parallel.
Reference: GRCh38 (no-alt analysis set) bowtie2 index and FASTA.

**Conda env** The conda environment for this project can be recreated from LoFreq_env.yaml. Any software not included in the env is loaded from Alpine through module load <tool> and is listed in the script where it is needed.

**Cluster jobs.** These were written for the CU Alpine HPC SLURM scheduler. 

**Python 3.** pandas is not needed. Third-party packages are `pysam`, `scipy` (mate
concordance) and `openpyxl` (Table S1).

**R.** dplyr, tidyr, data.table, ggplot2, patchwork, vcfR, maftools, ggseqlogo,
MutationalPatterns, GenomicRanges, BSgenome.Hsapiens.UCSC.hg38.

**OncoKB.** `local_oncokb_annotate.sh` uses
[oncokb/oncokb-annotator](https://github.com/oncokb/oncokb-annotator), which is not
included. Clone it into the project root and install its requirements:

```bash
git clone https://github.com/oncokb/oncokb-annotator tools/oncokb-annotator
python3 -m venv tools/oncokb-annotator/.venv
tools/oncokb-annotator/.venv/bin/pip install \
    -r tools/oncokb-annotator/requirements/common.txt \
    -r tools/oncokb-annotator/requirements/pip3.txt
```

It also needs an OncoKB API token (`export ONCOKB_API_TOKEN=...`); this token is free for academics but requires an application form and approval. Tokens are private and individual, not included with this repository. (More information can be found here)[https://www.oncokb.org/api-docs].


## Important notes

The number of genomic sites to look for impacts the LoFreq significance score since it adjusts for the number of tests performed. Historically, the script has been run with just the IDH mutant loci (`IDH_hotspots_hg38.bed`) and then for the entire amplicon panel (`hg38_OncoZoom_Panel.clean.bed`).


## Scripts

### Variant calling (SLURM, run on the cluster)

| Script | What it does |
|---|---|
| `final_IDH_analysis.slurm` | Array job over all samples in sets 1–3 (42). fastp merges overlapping pairs, bowtie2 aligns **merged reads only**, then bcftools mpileup and LoFreq are run at the IDH hotspot bases in `IDH_hotspots_hg38.bed`. |
| `final_IDH_results_tables.py` | Run after the array finishes. Writes `IDH_lofreq_results.tsv` (VAF, DP4, QUAL per mutation) and `IDH_bcftools_results.tsv` (VAF and DP4 from AD/ADF/ADR), one row per sample. Standard library only. |
| `troubleshooting/LoFreq_redo_old_set1_amplicon.slurm`, `..._set2_...` | Whole-panel pipeline for sets 1 and 2 (identical apart from the input set): fastp → bowtie2 → bcftools mpileup and LoFreq (whole panel, IDH regions, 20 bp windows, exact positions) → 0.1 % VAF filter → bam-readcount → vcf2maf/VEP. These produce the panel VCFs/MAFs and read counts used by the figure scripts. |

### QC (`QC_scripts/`)

| Script | What it does |
|---|---|
| `FastQC_set1.sbatch`, `FastQC_set2.sbatch` | FastQC on the raw FASTQs. |
| `QC_coverage.sbatch`, `QC_coverage_va_samples.sbatch` | `samtools bedcov` per amplicon, plus raw/passed/mapped read counts from the fastp JSON and BAM (sets 1–2 and set 3 respectively). |
| `summarize_covbed_coverage.py` | Summarises the per-sample coverage BEDs into one table (mean/SD coverage, read counts). |
| `filter_polyphen.py` | Keeps MAF variants with a PolyPhen call of possibly/probably damaging (optionally truncating variants too) and filters the matching VCFs to the same variants. |
| `idh_paired_realign.slurm` | Realigns R1/R2 as pairs without merging or base correction, then runs `idh_mate_concordance.py`. |
| `idh_mate_concordance.py` | For every read pair covering a hotspot, compares the R1 and R2 base. True variants, PCR errors and FFPE damage should appear in both mates; sequencing errors usually appear in one. Needs `pysam` and `scipy`. |

### Annotation and lookups

| Script | What it does |
|---|---|
| `make_oncokb_clinical_file.py` | Maps each sample's diagnosis to an OncoTree code (ANGS, HEMA) for the annotator's `-c` option. Vascular malformations have no code and are left out. |
| `local_oncokb_annotate.sh` | Runs OncoKB `MafAnnotator.py` (Genomic_Change queries, GRCh38) on every panel MAF. MAFs are split into 2,500-row chunks because the OncoKB API fails on single requests above ~15,000 rows. Re-running skips finished samples. Needs `ONCOKB_API_TOKEN`. |
| `lookup_mutation_vaf.R` | For a list of protein-level mutations, finds the matching MAF row (exact GRCh38 coordinates) and the LoFreq VAF. |
| `mutation_coordinates_lookup.md` | Reference notes: coordinates for additional driver hotspots and which of them the panel can detect. |

### Figures (`generating_figures/`)

| Script | What it does |
|---|---|
| `report_figures.Rmd` | Mutation heatmaps and VAF distribution plots for the panel data. |
| `SBS96_QC.Rmd` | SBS96 trinucleotide profiles of the unfiltered LoFreq calls as an assay-background QC, by sample and VAF bin, with cosine similarity to COSMIC signatures. |
| `SBS96_readcount.Rmd` | SBS96 profiles and per-base background substitution rates from raw bam-readcount counts at every panel position, with no variant-calling threshold. |
| `hotspot_sequence_logos.R` | Sequence-logo plots of alt-allele fraction ±10 bp around IDH1 R132 and IDH2 R172. Pass `lofreq` (default) to use LoFreq calls or `readcount` to use raw counts. |
| `make_updated_sup_table1.py` | Rebuilds Supplemental Table S1 with the final LoFreq and bcftools results and writes it to `final_IDH_results_combined.xlsx`. |

### Read-level BLAST (`BLAST_scripts/`)

An alignment-free check. Every read is searched against 37-mer reference sequences
(`IDH1_three_mutants_w_controls.fasta`) for IDH1/IDH2 wild type, the R132C, R132H and
R172K mutants, and a set of single-base negative controls. Only full-length matches
with no mismatches count (`blastn-short`, length ≥ 25, mismatches = 0). Results are
reported as mutant counts relative to the matching wild type.

| Script | What it does |
|---|---|
| `20260505_run_BLAST.sh`, `BLAST_master_jobinchain.sh` | Drivers that submit Steps 1–3 as a SLURM dependency chain (amplicon set and WES tumor/normal respectively). |
| `Step1_get_FASTAs.slurm` | Converts each sample's R1 + R2 FASTQ into one combined FASTA. |
| `Step2_split_FASTAs_BLAST.slurm` | Splits each FASTA into blocks with GNU parallel, runs blastn and counts perfect matches per reference sequence. |
| `Step3_make_final_summary_table.slurm` | Combines all samples into `<name>_final_BLAST_IDH_summary.tsv` (perfect matches, percent of reads, percent vs wild type). |
| `filter_results_by_percent.sh`, `Processing_final_table_any_IDH_mut_counts.sh` | Filter the summary to samples with any mutant reads or above a percent threshold. |
| `IDH1_three_mutants_w_controls.fasta`, `ref_db.*` | Reference sequences and the BLAST database built from them (`makeblastdb -dbtype nucl -parse_seqids`). |
| `Step2_run_BLAST.slurm`, `BLAST_resumable.sh`, `Alpine_BLAST_pipeline_w_controls_bash_script.sh`, `bash_Step1_get_FASTAs.sh` | Earlier single-script and debugging versions of the same pipeline, kept for reference. |

### Comparisons with the earlier calls (`troubleshooting/`)

The IDH calls were first made in an earlier LoFreq analysis by a collaborator. These
scripts check the re-run against those VCFs, which they expect in `collaborator_vcf_files/`.

| Script | What it does |
|---|---|
| `compare_vs_collaborator.py` | Compares every IDH hotspot call set (exact positions, 20 bp windows, IDH amplicons, whole panel, final LoFreq/bcftools, published Table S1) against the earlier IDH-only calls. Writes long and summary tables and an HTML report. |
| `compare_collaborator_vaf.R` | Compares VAFs from the panel re-run with the earlier raw and filtered panel VCFs (run after `lookup_mutation_vaf.R`). |
| `filter_comparison_hotspots.R` | Restricts that comparison to the curated driver-hotspot list. |


## Before running!

- **Download scripts** Download the main script (`final_IDH_analysis.slurm`) or clone this repository as a folder named `scripts/` inside the project root (the folder that holds the data)
- **Edit file paths and sbatch headers.** The SLURM scripts contain cluster paths
  (`/scratch/alpine/$USER/...`, `/projects/$USER/...`, `/pl/active/...`), account and
  partition names, and array sizes for this dataset. Change them to match your system
  and sample count.
  Also adjust the #SBATCH headers as needed to match array size, log output path and personal email for alerts as needed.
- **Inputs not included here:** sequencing data, oncoKB API token, and sample keys.

Typical order: whole-panel LoFreq runs → final IDH run → results tables → QC and BLAST
checks → annotation → figures and Table S1.

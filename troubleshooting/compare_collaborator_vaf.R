# Compare VAFs for the mutation list between the HPC re-run VCFs (vcf_files/Oncozoom_panel,
# already looked up in mutation_list_with_vaf.tsv by lookup_mutation_vaf.R) and the collaborator's
# original LoFreq VCFs ("collaborator_vcf_files/Set1|Set2"), both raw .vcf and filtered .flt.vcf.
# Same hg38 coordinates, so the join is on sample + CHROM/POS/REF/ALT.
#
# Run from the project root after lookup_mutation_vaf.R: Rscript scripts/troubleshooting/compare_collaborator_vaf.R

suppressPackageStartupMessages({
  library(dplyr)
  library(vcfR)
})

ours <- read.delim("mutation_list_with_vaf.tsv", stringsAsFactors = FALSE,
                   colClasses = c(Start_Position = "integer"))

read_vcf_af <- function(f) {
  v <- read.vcfR(f, verbose = FALSE)
  fix <- as.data.frame(v@fix, stringsAsFactors = FALSE)
  fix$AF <- extract.info(v, "AF", as.numeric = TRUE)
  fix$DP <- extract.info(v, "DP", as.numeric = TRUE)
  fix$Tumor_Sample_Barcode <- sub("\\.(flt\\.)?vcf(\\.gz)?$", "", basename(f))
  fix %>%
    transmute(Tumor_Sample_Barcode, Chromosome = CHROM, Start_Position = as.integer(POS),
              Ref = REF, Alt = ALT, AF, DP)
}

collaborator_files <- list.files(c("collaborator_vcf_files/Set1", "collaborator_vcf_files/Set2"),
                         pattern = "\\.vcf$", full.names = TRUE)
collaborator_raw <- bind_rows(lapply(grep("\\.flt\\.vcf$", collaborator_files, value = TRUE, invert = TRUE), read_vcf_af)) %>%
  rename(Collaborator_raw_DP = DP, Collaborator_raw_AF = AF)
collaborator_flt <- bind_rows(lapply(grep("\\.flt\\.vcf$", collaborator_files, value = TRUE), read_vcf_af)) %>%
  rename(Collaborator_flt_DP = DP, Collaborator_flt_AF = AF)

join_by_cols <- c("Tumor_Sample_Barcode", "Chromosome", "Start_Position", "Ref", "Alt")

comparison <- ours %>%
  rename(HPC_DP = Read_Depth, HPC_VAF_pct = VAF_pct) %>%
  left_join(collaborator_raw, by = join_by_cols) %>%
  left_join(collaborator_flt, by = join_by_cols) %>%
  mutate(
    Collaborator_raw_VAF_pct = round(100 * Collaborator_raw_AF, 3),
    Collaborator_flt_VAF_pct = round(100 * Collaborator_flt_AF, 3),
    VAF_diff_pct = round(HPC_VAF_pct - Collaborator_raw_VAF_pct, 3),
    in_Collaborator_raw = !is.na(Collaborator_raw_AF),
    in_Collaborator_flt = !is.na(Collaborator_flt_AF)
  ) %>%
  select(Hugo_Symbol, Variant_Classification, Tumor_Sample_Barcode, HGVSp_Short, HGVSc,
         Chromosome, Start_Position, Ref, Alt,
         HPC_DP, HPC_VAF_pct, Collaborator_raw_DP, Collaborator_raw_VAF_pct, Collaborator_flt_DP, Collaborator_flt_VAF_pct,
         VAF_diff_pct, in_Collaborator_raw, in_Collaborator_flt, match_status)

write.table(comparison, "mutation_list_vaf_comparison.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

cat("rows:", nrow(comparison), "\n")
cat("found in Collaborator raw .vcf:", sum(comparison$in_Collaborator_raw),
    " | in Collaborator .flt.vcf:", sum(comparison$in_Collaborator_flt), "\n")
both <- filter(comparison, in_Collaborator_raw)
cat("HPC vs Collaborator raw VAF (n =", nrow(both), "): Pearson r =",
    round(cor(both$HPC_VAF_pct, both$Collaborator_raw_VAF_pct), 3),
    " | median |diff| =", median(abs(both$VAF_diff_pct)), "pct points",
    " | max |diff| =", max(abs(both$VAF_diff_pct)), "\n")

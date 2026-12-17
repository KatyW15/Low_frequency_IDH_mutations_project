# Look up genomic coordinates + VAF for a list of protein-level mutations.
#
# Input: mutation_list_input.tsv (Hugo_Symbol, Variant_Classification,
# Tumor_Sample_Barcode, HGVSp_Short). Rather than back-translating protein changes
# (ambiguous - codon degeneracy/transcript choice), each row is matched to the VEP
# MAF row it came from, which already carries the exact GRCh38 coordinates. VAF then
# comes from the matching LoFreq VCF's INFO/AF, same join as report_figures.Rmd
# (the MAFs' t_depth/t_alt_count columns are blank).
#
# Run from the project root: Rscript scripts/lookup_mutation_vaf.R

suppressPackageStartupMessages({
  library(dplyr)
  library(vcfR)
})

input <- read.delim("mutation_list_input.tsv", stringsAsFactors = FALSE) %>%
  mutate(input_row = row_number())

## all panel MAFs (unfiltered, so every listed variant should be present)
maf_files <- list.files("maf_files/Oncozoom_panel", pattern = "\\.vep\\.maf$", full.names = TRUE)
maf_cols <- c("Hugo_Symbol", "Tumor_Sample_Barcode", "HGVSp_Short", "Chromosome",
              "Start_Position", "End_Position", "Reference_Allele", "Tumor_Seq_Allele2",
              "HGVSc", "Transcript_ID", "Exon_Number", "vcf_pos")
maf_df <- bind_rows(lapply(maf_files, function(f) {
  read.delim(f, comment.char = "#", stringsAsFactors = FALSE, quote = "",
             colClasses = "character")[, maf_cols]
})) %>%
  mutate(vcf_pos = as.integer(vcf_pos))

## all panel VCFs - CHROM/POS/REF/ALT + INFO/AF and INFO/DP
read_vcf_af <- function(f) {
  v <- read.vcfR(f, verbose = FALSE)
  fix <- as.data.frame(v@fix, stringsAsFactors = FALSE)
  fix$vcf_AF <- extract.info(v, "AF", as.numeric = TRUE)
  fix$vcf_DP <- extract.info(v, "DP", as.numeric = TRUE)
  fix$Tumor_Sample_Barcode <- sub("\\.(flt\\.)?vcf(\\.gz)?$", "", basename(f))
  fix[, c("Tumor_Sample_Barcode", "CHROM", "POS", "REF", "ALT", "vcf_AF", "vcf_DP")]
}
vcf_files <- list.files("vcf_files/Oncozoom_panel", pattern = "\\.vcf(\\.gz)?$", full.names = TRUE)
vcf_af <- bind_rows(lapply(vcf_files, read_vcf_af)) %>%
  mutate(POS = as.integer(POS))

## input -> MAF (coordinates) -> VCF (VAF)
result <- input %>%
  left_join(maf_df, by = c("Tumor_Sample_Barcode", "Hugo_Symbol", "HGVSp_Short"),
            relationship = "many-to-many") %>%
  left_join(vcf_af,
            by = c("Tumor_Sample_Barcode", "Chromosome" = "CHROM", "vcf_pos" = "POS",
                   "Reference_Allele" = "REF", "Tumor_Seq_Allele2" = "ALT")) %>%
  group_by(input_row) %>%
  mutate(n_matches = sum(!is.na(Chromosome))) %>%
  ungroup() %>%
  mutate(
    VAF_pct = round(100 * vcf_AF, 3),
    match_status = case_when(
      is.na(Chromosome) ~ "no_maf_match",
      is.na(vcf_AF) ~ "maf_match_no_vcf_af",
      n_matches > 1 ~ "multiple_nucleotide_matches",
      TRUE ~ "ok"
    )
  ) %>%
  select(Hugo_Symbol, Variant_Classification, Tumor_Sample_Barcode, HGVSp_Short,
         HGVSc, Chromosome, Start_Position, End_Position,
         Ref = Reference_Allele, Alt = Tumor_Seq_Allele2, Transcript_ID, Exon_Number,
         Read_Depth = vcf_DP, VAF_pct, match_status)

write.table(result, "mutation_list_with_vaf.tsv", sep = "\t", quote = FALSE,
            row.names = FALSE, na = "")

cat("input rows:", nrow(input), " output rows:", nrow(result), "\n")
print(table(result$match_status))

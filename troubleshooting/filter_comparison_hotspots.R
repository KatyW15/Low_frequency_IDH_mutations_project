# Filter mutation_list_vaf_comparison.tsv (compare_collaborator_vaf.R) down to the curated hotspot
# list in Amplicon_seq_Oncogene_panel.txt.
#
# Two kinds of match, labelled in match_type:
#   exact_site - lines that reduce to one AA change ("TP53 R175H"), parsed with the same
#                parse_hotspot_line() logic as report_figures.Rmd
#   gene_level - lines describing a class of mutation rather than a site ("ATM truncating
#                / recurrent splice/frameshift hotspots"); matched as truncating/splice
#                calls in that gene (APC restricted to the mutation cluster region)
# Lines that are indels, CNVs, the TERT promoter, or too vague to apply are not matched.
#
# Run from the project root after compare_collaborator_vaf.R: Rscript scripts/troubleshooting/filter_comparison_hotspots.R

suppressPackageStartupMessages(library(dplyr))

comparison <- read.delim("mutation_list_vaf_comparison.tsv", stringsAsFactors = FALSE)

## human-readable sample names (sample_key.txt, as in the report) + diagnosis
sample_key <- read.delim("sample_key.txt", stringsAsFactors = FALSE)
names(sample_key) <- c("Sample_Name", "File_ID")
diagnosis <- read.csv("Angiosarcoma sample key.csv", stringsAsFactors = FALSE)
sample_key <- sample_key %>%
  left_join(diagnosis %>% select(File_ID = Sample, Diagnosis), by = "File_ID")

comparison <- comparison %>%
  mutate(File_ID = sub("_S[0-9]+_L[0-9]+$", "", Tumor_Sample_Barcode)) %>%
  left_join(sample_key, by = "File_ID") %>%
  select(-File_ID) %>%
  relocate(Sample_Name, Diagnosis, .before = Tumor_Sample_Barcode)

panel_lines <- readLines("Amplicon_seq_Oncogene_panel.txt", warn = FALSE)
panel_lines <- trimws(panel_lines[nzchar(trimws(panel_lines))])

parse_hotspot_line <- function(line) {
  clean <- gsub("\\([^)]*\\)", "", line)          # drop parenthetical asides
  clean <- trimws(gsub("\\s+", " ", clean))
  tokens <- strsplit(clean, " ")[[1]]
  if (length(tokens) < 2) return(NULL)
  gene <- tokens[1]
  # trailing lowercase typos, e.g. "D176Nm" -> "D176N"
  rest_tokens <- sub("^([A-Z][0-9]+[A-Z*]+)[a-z]+$", "\\1", tokens[-1])

  codes <- character(0)
  for (tok in rest_tokens) {
    if (grepl("^[A-Z][0-9]+[A-Z*]+$", tok) || grepl("^X[0-9]+_splice$", tok)) {
      codes <- c(codes, tok)
    } else if (grepl("^[A-Z][0-9]+[A-Z](/[A-Z])+$", tok)) {
      # shared-position shorthand for multiple alleles, e.g. "G34R/V" -> G34R, G34V
      m <- regmatches(tok, regexec("^([A-Z][0-9]+)([A-Z])((?:/[A-Z])+)$", tok))[[1]]
      alts <- c(m[3], strsplit(sub("^/", "", m[4]), "/")[[1]])
      codes <- c(codes, paste0(m[2], alts))
    }
  }
  if (length(codes) == 0) return(NULL)
  data.frame(gene = gene, code = unique(codes), list_item = line, stringsAsFactors = FALSE)
}

exact_sites <- bind_rows(lapply(panel_lines, parse_hotspot_line))

exact_hits <- comparison %>%
  mutate(code = sub("^p\\.", "", HGVSp_Short)) %>%
  inner_join(exact_sites, by = c("Hugo_Symbol" = "gene", "code")) %>%
  mutate(match_type = "exact_site") %>%
  select(-code)

## gene-level lines -> truncating/splice calls in the named gene(s)
truncating <- c("Nonsense_Mutation", "Splice_Site", "Frame_Shift_Del", "Frame_Shift_Ins")
gene_level_rules <- list(
  list(pattern = "^APC truncating", genes = "APC", classes = truncating, codons = c(1286, 1513)),
  list(pattern = "^ATM truncating", genes = "ATM", classes = truncating),
  list(pattern = "^NF1 splice/truncating", genes = "NF1", classes = truncating),
  list(pattern = "^TSC1/TSC2 truncating", genes = c("TSC1", "TSC2"), classes = truncating),
  list(pattern = "^MLH1/ ?MSH2", genes = c("MLH1", "MSH2"), classes = truncating),
  list(pattern = "^CDKN2A", genes = "CDKN2A", classes = "Splice_Site")
)

gene_level_hits <- bind_rows(lapply(gene_level_rules, function(r) {
  line <- grep(r$pattern, panel_lines, value = TRUE)[1]
  hits <- comparison %>%
    filter(Hugo_Symbol %in% r$genes, Variant_Classification %in% r$classes)
  if (!is.null(r$codons)) {
    codon <- as.integer(sub("^p\\.[A-Z]([0-9]+).*$", "\\1", hits$HGVSp_Short))
    hits <- hits[!is.na(codon) & codon >= r$codons[1] & codon <= r$codons[2], ]
  }
  mutate(hits, list_item = line, match_type = "gene_level")
}))

hotspot_hits <- bind_rows(exact_hits, gene_level_hits) %>%
  arrange(match_type, Hugo_Symbol, HGVSp_Short, Tumor_Sample_Barcode) %>%
  select(list_item, match_type, everything())

write.table(hotspot_hits, "mutation_list_vaf_comparison_hotspots.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")

cat(nrow(hotspot_hits), "rows written (", sum(hotspot_hits$match_type == "exact_site"),
    "exact-site,", sum(hotspot_hits$match_type == "gene_level"), "gene-level )\n")
cat("APC truncating calls outside the MCR (not included):\n")
print(comparison %>% filter(Hugo_Symbol == "APC", Variant_Classification %in% truncating) %>%
        select(Tumor_Sample_Barcode, HGVSp_Short))

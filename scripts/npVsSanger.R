# Sanger vs. Nanopore SNV analysis for NAGeno benchamrk
# Input: Sanger results/ranges (xlsx), Nanopore results/ranges (tsv),
#        sample type assignment (tsv), CDS-chromosome conversion table (tsv)

library(readr)
library(readxl)
library(dplyr)
library(tidyr)
library(DescTools)  # CCC

##### Paths ####################################################################
dir <- "genotyping/analysis/"
np_dir <- "genotyping/np_amplicon_geno/"
sanger_file <- paste0(dir, "all_sanger.xlsx")
np_muts_file <- paste0(np_dir, "analysis/all_geno_pc.tsv")
np_ranges_file <- paste0(np_dir, "analysis/np_seq_ranges.tsv")
type_file <- paste0(np_dir, "analysis/tumorClAssignment.tsv")
conversion_file <- paste0(np_dir, "CDS_chr_conversion.tsv")

##### Import Sanger data #######################################################
sanger_ranges <- data.frame(read_xlsx(sanger_file, col_names = TRUE, sheet = 3))
# remove duplicates caused by alt and wt (identical muts per sample and sangerID)
sanger_ranges <- sanger_ranges %>%
  distinct(sample, sangerID, gene, sangerSeqStart, sangerSeqEnd, .keep_all = TRUE)

sanger_muts <- data.frame(read_xlsx(sanger_file, col_names = TRUE, sheet = 2))
sanger_muts$method <- "sanger_muts"
sanger_muts$mut_c_strp <- sub(">(.*)", "", sanger_muts$MutcDNA)
sanger_muts <- sanger_muts %>%
  distinct(sample, sangerID, gene, LocationCDS, LocationChr, MutcDNA, .keep_all = TRUE)

##### Import Nanopore data #####################################################
np_muts <- data.frame(read_tsv(np_muts_file, col_names = TRUE))
np_muts$method <- "nanopore"
np_muts$mut_c_strp <- sub(">(.*)", "", np_muts$HGVS.c)
np_muts$POS_CDS <- as.numeric(gsub("c\\.(\\d+)[A-Z]>[A-Z]", "\\1", np_muts$HGVS.c))

np_ranges <- data.frame(read_tsv(np_ranges_file, col_names = TRUE))
np_ranges <- np_ranges[, -6]

# Remove SRSF2 from the Nanopore data (not covered by Sanger)
np_muts <- subset(np_muts, GENE != "SRSF2")
np_ranges <- subset(np_ranges, gene != "SRSF2")

##### Combine mutations from both methods ######################################
# Unique mutation list: mutations detected by either Sanger or Nanopore
intersected_mutations <- bind_rows(
  sanger_muts %>%
    select(sample, gene, LocationCDS, LocationChr, MutPercentage, sangerID, MutcDNA) %>%
    rename(sangerAF = MutPercentage, mutCDS = MutcDNA),
  np_muts %>%
    select(SAMPLE_STRIPPED, GENE, POS, POS_CDS, npAF, HGVS.c) %>%
    rename(sample = SAMPLE_STRIPPED, gene = GENE, LocationChr = POS,
           LocationCDS = POS_CDS, mutCDS = HGVS.c)
)

# Collapse to one row per mutation and sample. Rows that cannot be collapsed
# without data loss (e.g. several sangerIDs for the same mutation) are set aside
# and re-added afterwards.
intersected_mutations_collapsed <- intersected_mutations %>%
  group_by(sample, gene, LocationCDS, LocationChr, mutCDS) %>%
  mutate(
    unique_sangerAF = n_distinct(na.omit(sangerAF)),
    unique_sangerID = n_distinct(na.omit(sangerID)),
    unique_npAF = n_distinct(na.omit(npAF))
  ) %>%
  filter(unique_sangerAF <= 1 & unique_sangerID <= 1 & unique_npAF <= 1) %>%
  summarize(
    sangerAF = first(na.omit(sangerAF)),
    sangerID = first(na.omit(sangerID)),
    npAF = first(na.omit(npAF)),
    .groups = "drop"
  ) %>%
  bind_rows(anti_join(intersected_mutations, .,
                      by = c("sample", "gene", "LocationCDS", "LocationChr", "mutCDS")))

# Add sequencing ranges and sangerID for np-detected mutations
intersected_mutations_collapsed <- intersected_mutations_collapsed %>%
  left_join(sanger_ranges %>% select(sample, gene, sangerSeqStart, sangerSeqEnd, sangerID),
            by = c("sample", "gene")) %>%
  left_join(np_ranges %>% select(sample, gene, npSeqStart, npSeqEnd), by = c("sample", "gene"))
intersected_mutations_collapsed$sangerID <- intersected_mutations_collapsed$sangerID.y
intersected_mutations_collapsed <- intersected_mutations_collapsed[, -c(7, 11)]

# Fill missing Sanger ranges per sample and gene
sanger_range_lookup <- intersected_mutations_collapsed %>%
  filter(!is.na(sangerSeqStart) & !is.na(sangerSeqEnd)) %>%
  distinct(sample, gene, sangerSeqStart, sangerSeqEnd)

intersected_mutations_collapsed <- intersected_mutations_collapsed %>%
  select(sample, gene, LocationCDS, LocationChr, mutCDS, sangerAF, sangerID, npAF,
         npSeqStart, npSeqEnd) %>%
  distinct() %>%
  left_join(sanger_range_lookup, by = c("sample", "gene")) %>%
  mutate(
    covered_sanger = LocationCDS > sangerSeqStart & LocationCDS < sangerSeqEnd,
    covered_np = LocationChr > npSeqStart & LocationChr < npSeqEnd
  )

# AF = 0 for covered but non-detected mutations, AF = -1 for mutations outside the range
intersected_mutations_collapsed <- intersected_mutations_collapsed %>%
  mutate(
    sangerAF = ifelse(covered_sanger,
                      ifelse(is.na(sangerAF), 0, sangerAF),
                      ifelse(is.na(sangerAF), sangerAF, -1)),
    npAF = ifelse(covered_np,
                  ifelse(is.na(npAF), 0, npAF),
                  ifelse(is.na(npAF), npAF, -1))
  )
# sangerAF = -1 are range artifacts
intersected_mutations_collapsed <- subset(intersected_mutations_collapsed, sangerAF != -1)
intersected_mutations_collapsed <- data.frame(intersected_mutations_collapsed)

# Remove samples that are not covered by both methods
missing_genes <- unique(subset(intersected_mutations_collapsed,
                               is.na(covered_np) | is.na(covered_sanger))$sample)
intersected_mutations_collapsed <- subset(intersected_mutations_collapsed,
                                          !sample %in% missing_genes)

# Mutation identifiers
intersected_mutations_collapsed$mutCDS_strp <- gsub("^(c\\.\\d+[A-Z])>[A-Z]", "\\1",
                                                    intersected_mutations_collapsed$mutCDS)
intersected_mutations_collapsed$mutID <- paste0(intersected_mutations_collapsed$gene, "_",
                                                intersected_mutations_collapsed$mutCDS_strp)
intersected_mutations_collapsed$mutSampleID <- paste0(intersected_mutations_collapsed$mutID, "_",
                                                      intersected_mutations_collapsed$sample)


# Long format: one row per mutation, sample and method
all_muts <- intersected_mutations_collapsed %>%
  pivot_longer(
    cols = c(npAF, sangerAF),
    names_to = c("method", ".value"),
    names_pattern = "(.*)(AF)"
  )
all_muts <- data.frame(all_muts)
all_muts$method[all_muts$method == "np"] <- "nanopore"
all_muts$mutCDS_strp <- gsub("^(c\\.\\d+[A-Z])>[A-Z]", "\\1", all_muts$mutCDS)

# S7 has no mutations and needs to be added manually for full comparison
s7 <- data.frame(
  sample = "S7", gene = "GNA11", LocationCDS = 626, LocationChr = 3118944,
  mutCDS = "c.626A>T", sangerID = "EF73443284",
  npSeqStart = 3118717, npSeqEnd = 3119588, sangerSeqStart = 601, sangerSeqEnd = 735,
  covered_sanger = TRUE, covered_np = TRUE,
  mutCDS_strp = "c.626A", mutID = "GNA11_c.626A", mutSampleID = "GNA11_c.626A_S7",
  AF = 0
)
all_muts <- rbind(all_muts,
                  cbind(s7, method = "nanopore"),
                  cbind(s7, method = "sanger"))


# Metrics for the Bland-Altman plots
intersected_mutations_collapsed$AF_diff <- intersected_mutations_collapsed$sangerAF -
  intersected_mutations_collapsed$npAF

# Sample type (cell line / tumor)
type_assign <- read_tsv(type_file)
intersected_mutations_collapsed <- intersected_mutations_collapsed %>%
  left_join(type_assign %>% select(sample, type), by = "sample")

##### Bland-Altman plots #######################################################
# Limits of agreement: mean difference +/- 1.96 SD
ba_limits <- function(data) {
  n <- nrow(data)
  m <- mean(data$AF_diff)
  s <- sd(data$AF_diff)
  c(n = n, mean = m, sd = s,
    upper = m + 1.96 * s, lower = m - 1.96 * s)
}

mutations_both <- subset(intersected_mutations_collapsed, sangerAF != 0)  # SNVs detected by both methods

# Limits of agreement
ba_limits(intersected_mutations_collapsed)
ba_limits(mutations_both)
ba_limits(subset(intersected_mutations_collapsed, type == "cell_line"))
ba_limits(subset(intersected_mutations_collapsed, type == "tumor"))
ba_limits(subset(mutations_both, type == "cell_line"))
ba_limits(subset(mutations_both, type == "tumor"))

##### Summary statistics #######################################################
all_muts$mutID_ext <- paste0(all_muts$gene, "_", all_muts$mutCDS)
all_muts$mutSampleID_ext <- paste0(all_muts$gene, "_", all_muts$mutCDS, "_", all_muts$sample)

count_unique <- function(data, col) length(unique(data[[col]]))
detected_s <- subset(all_muts, AF > 0 & method == "sanger")
detected_np <- subset(all_muts, AF > 0 & method == "nanopore")
detected_any <- subset(all_muts, AF > 0)

stats <- data.frame(
  sanger = c(count_unique(detected_s, "mutID_ext"), count_unique(detected_s, "mutSampleID_ext")),
  nanopore = c(count_unique(detected_np, "mutID_ext"), count_unique(detected_np, "mutSampleID_ext")),
  total = c(count_unique(detected_any, "mutID_ext"), count_unique(detected_any, "mutSampleID_ext")),
  row.names = c("individual SNVs", "total SNVs")
)
stats$sanger_percent <- round(stats$sanger / stats$total, 2)
stats$nanopore_percent <- round(stats$nanopore / stats$total, 2)
stats

# Allele frequencies reported by Nanopore for Sanger AF = 0 and Sanger AF = 1
nrow(subset(intersected_mutations_collapsed, sangerAF == 0))
max(subset(intersected_mutations_collapsed, sangerAF == 0)$npAF)
median(subset(intersected_mutations_collapsed, sangerAF == 0)$npAF)

nrow(subset(intersected_mutations_collapsed, sangerAF == 1))
nrow(subset(intersected_mutations_collapsed, npAF < 1 & sangerAF == 1))
intersected_mutations_collapsed[intersected_mutations_collapsed$npAF < 1 &
                                  intersected_mutations_collapsed$sangerAF == 1, "sample"]
min(subset(intersected_mutations_collapsed, sangerAF == 1)$npAF)
median(subset(intersected_mutations_collapsed, sangerAF == 1)$npAF)

max(intersected_mutations_collapsed$npAF)
min(intersected_mutations_collapsed$npAF)
median(intersected_mutations_collapsed$npAF)

# Agreement categories
nrow(subset(intersected_mutations_collapsed, sangerAF == 1 & npAF == 1))  # both AF = 1
nrow(subset(intersected_mutations_collapsed, sangerAF == 0 & npAF != 0))  # Sanger 0, np detected
nrow(subset(intersected_mutations_collapsed, sangerAF == 1 & npAF != 1))  # Sanger 1, np < 1
nrow(subset(intersected_mutations_collapsed, npAF == 0 & sangerAF != 0))  # np 0, Sanger detected
nrow(subset(intersected_mutations_collapsed, npAF == 1 & sangerAF != 1))  # np 1, Sanger < 1
nrow(subset(intersected_mutations_collapsed,
            sangerAF != 0 & sangerAF != 1 & npAF != 0 & npAF != 1))       # both between 0 and 1


# concordance

CCC(intersected_mutations_collapsed$sangerAF, intersected_mutations_collapsed$npAF)$rho.c
CCC(subset(intersected_mutations_collapsed, type == "cell_line")$sangerAF,
    subset(intersected_mutations_collapsed, type == "cell_line")$npAF)$rho.c
CCC(subset(intersected_mutations_collapsed, type == "tumor")$sangerAF,
    subset(intersected_mutations_collapsed, type == "tumor")$npAF)$rho.c

##### Sequenced positions covered by both methods ##############################
sanger_ranges$sampleGeneID <- paste0(sanger_ranges$sample, "_", sanger_ranges$gene)
np_ranges$sampleGeneID <- paste0(np_ranges$sample, "_", np_ranges$gene)

# Sample x gene combinations present in only one method
sanger_ranges[!(sanger_ranges$sampleGeneID %in% np_ranges$sampleGeneID), ]
np_ranges[!(np_ranges$sampleGeneID %in% sanger_ranges$sampleGeneID), ]

ranges_cat <- np_ranges %>%
  select(sample, contig, gene, npSeqStart, npSeqEnd, sampleGeneID) %>%
  full_join(sanger_ranges %>%
              select(SubjectID, sangerSeqStart, sangerSeqEnd, sangerID, primer, sampleGeneID),
            by = "sampleGeneID") %>%
  # rows without sample or sangerID are covered by only one method
  drop_na(sample, sangerID)

# Exon (first or second) and strand
ranges_cat$region <- "exon1"
ranges_cat[ranges_cat$gene == "GNA11" & ranges_cat$sangerSeqStart >= 734, "region"] <- "exon2"
ranges_cat[ranges_cat$gene == "SF3B1" & ranges_cat$sangerSeqStart >= 2077, "region"] <- "exon2"
ranges_cat$strand <- "-"
ranges_cat[ranges_cat$gene == "GNA11", "strand"] <- "+"

# Convert Nanopore chromosomal positions to CDS positions
conversion <- data.frame(read_tsv(conversion_file, col_names = TRUE))
ranges_cat$npSeqStartCDS <- -1
ranges_cat$npSeqEndCDS <- -1

for (i in 1:nrow(ranges_cat)) {
  conv <- conversion[conversion$gene == ranges_cat[i, "gene"] &
                       conversion$region == ranges_cat[i, "region"], "conversion"]
  start <- ranges_cat[i, "npSeqStart"]
  end <- ranges_cat[i, "npSeqEnd"]
  if (ranges_cat[i, "strand"] == "+") {
    ranges_cat[i, "npSeqStartCDS"] <- start - conv
    ranges_cat[i, "npSeqEndCDS"] <- end - conv
  } else {
    ranges_cat[i, "npSeqStartCDS"] <- conv - end
    ranges_cat[i, "npSeqEndCDS"] <- conv - start
  }
}

# Range covered by both methods, restricted to the exon sequence
ranges_cat$commonSeqStart <- pmax(ranges_cat$sangerSeqStart, ranges_cat$npSeqStartCDS)
ranges_cat$commonSeqEnd <- pmin.int(ranges_cat$sangerSeqEnd, ranges_cat$npSeqEndCDS)

for (i in 1:nrow(ranges_cat)) {
  exon <- conversion[conversion$gene == ranges_cat[i, "gene"] &
                       conversion$region == ranges_cat[i, "region"], ]
  if (ranges_cat[i, "commonSeqStart"] < exon$exonStart) ranges_cat[i, "commonSeqStart"] <- exon$exonStart
  if (ranges_cat[i, "commonSeqEnd"] > exon$exonEnd) ranges_cat[i, "commonSeqEnd"] <- exon$exonEnd
}
ranges_cat$commonLength <- ranges_cat$commonSeqEnd - ranges_cat$commonSeqStart + 1

# Each sample, gene and exon must occur only once
ranges_cat$sampleGeneRegionID <- paste0(ranges_cat$sample, "_", ranges_cat$gene, "_", ranges_cat$region)
any(duplicated(ranges_cat$sampleGeneRegionID))

ranges_cat <- ranges_cat %>%
  left_join(type_assign %>% select(sample, type), by = "sample")

# Total positions sequenced by both methods (overall, cell lines, tumors)
sum(ranges_cat$commonLength)
sum(subset(ranges_cat, type == "cell_line")$commonLength)
sum(subset(ranges_cat, type == "tumor")$commonLength)

# Number of SNVs detected per method
nrow(subset(all_muts, method == "sanger" & AF > 0))
nrow(subset(all_muts, method == "nanopore" & AF > 0))

##### Detection tables (Sanger rows x Nanopore columns #########################
# The AF = 0 / AF = 0 cell is the number of covered positions without a detected SNV
# (hard-coded: total sequenced positions minus SNVs detected by either method).
detection_table_fn <- function(data, n_both_zero) {
  data.frame(
    np_zero = c(n_both_zero,
                nrow(subset(data, npAF == 0 & sangerAF > 0 & sangerAF < 1)),
                nrow(subset(data, npAF == 0 & sangerAF == 1))),
    np_between = c(nrow(subset(data, npAF > 0 & npAF < 1 & sangerAF == 0)),
                   nrow(subset(data, npAF > 0 & npAF < 1 & sangerAF > 0 & sangerAF < 1)),
                   nrow(subset(data, npAF > 0 & npAF < 1 & sangerAF == 1))),
    np_one = c(nrow(subset(data, npAF == 1 & sangerAF == 0)),
               nrow(subset(data, npAF == 1 & sangerAF > 0 & sangerAF < 1)),
               nrow(subset(data, npAF == 1 & sangerAF == 1))),
    row.names = c("sanger_zero", "sanger_between", "sanger_one")
  )
}

detection_table <- detection_table_fn(intersected_mutations_collapsed, 34985)
detection_table_CL <- detection_table_fn(subset(intersected_mutations_collapsed, type == "cell_line"), 11042)
detection_table_tumor <- detection_table_fn(subset(intersected_mutations_collapsed, type == "tumor"), 23943)

detection_table
detection_table_CL
detection_table_tumor

##### Agreement metrics ########################################################
# tp, fp, fn are hard-coded from the detection tables above
agreement_metrics <- function(tp, fp, fn) {
  data.frame(tp, fp, fn,
             precision = tp / (tp + fp),
             recall = tp / (tp + fn),
             jaccard = tp / (tp + fp + fn),
             dice = 2 * tp / (2 * tp + fp + fn))
}

# SNV detection: Nanopore vs. Sanger
snv_agreement <- rbind(
  all = agreement_metrics(79, 16, 0),
  cell_line = agreement_metrics(21, 14, 0),
  tumor = agreement_metrics(58, 2, 0)
)
snv_agreement

# Second-allele detection, Nanopore taken as reference
second_allele_agreement <- rbind(
  all = agreement_metrics(68, 0, 25),
  cell_line = agreement_metrics(17, 0, 18),
  tumor = agreement_metrics(51, 0, 7)
)
second_allele_agreement

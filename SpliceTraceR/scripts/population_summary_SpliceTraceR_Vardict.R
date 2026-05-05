#!/usr/bin/env Rscript

################################################################################################################
## Filename: SpliceTraceR_Summary
## Created: Aug 26, 2025
## Author(s): Muneeza Maqsood
##
## Purpose: 
##      - to generate a population summary of amalgamated variants from all the samples in a batch
##          
## Instructions:  
##      - perform analysis on the output directory
##      - execute bash script 
##         
################################################################################################################

#Set working directory

setwd("./vardict/output/")


## load library
library(pacman)

p_load("tidyverse", 
       "Biostrings", 
       "BSgenome.Hsapiens.UCSC.hg19", 
       "dplyr", 
       "stringr",
       "randomForest",
       "DT", "ggplot2", "data.table")

pacman::p_load(readxl, tidyverse, xlsx, data.table, dplyr, purrr, matrixStats, ggplot2, openxlsx, magrittr, gapminder, txdbmaker, GenomicRanges)
options(scipen = 999)


# Make the annotating function. It will annotate the intervals with gene_Ids
annotateIntervals <-function(intervals, txdb){
  stopifnot(is(intervals, "GRanges"), is(txdb, "TxDb"))
  anno = genes(txdb)
  olaps = findOverlaps(intervals, anno)
  mcols(olaps)$gene_id = genes$gene_id[subjectHits(olaps)]
  intervals_factor = factor(queryHits(olaps), levels=seq_len(queryLength(olaps)))
  intervals$gene_id = splitAsList(mcols(olaps)$gene_id, intervals_factor)
  intervals
}

# Using the reference fasta and fai files (we use for mapping) I created a .bed file with Chr info and lengths and removed other
# columns except the 1st 3 and saved the file as .csv
### Creating txdb object to annotate the coordinates:
# Reading the bed file:
bed <- read.table("../../database/WholeGenomeFasta/human_hg19.csv", header = F, sep = ",")
# Used the bed file info to generate chrominfo obj
chrominfo <- data.frame(chrom = bed[,1],
                        length = bed[, 3]) %>% mutate(is_circular = FALSE)
# Copied RefSeq_hg19 url from Google (NCBI)
metadata <- data.frame(name = "Resource URL",
                       value = paste0("https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.25/"))
# Putting the objects created above in the following function to create the txdb obj
txdb <- makeTxDbFromGFF(
  file = "../../database/GCF_000001405.25_GRCh37.p13_genomic.gtf",
  format = "gtf",
  dataSource = "entrez",
  organism = "Homo sapiens"
)
chrom_map <- c(
  "1"  = "NC_000001.10",
  "2"  = "NC_000002.11",
  "3"  = "NC_000003.11",
  "4"  = "NC_000004.11",
  "5"  = "NC_000005.9",
  "6"  = "NC_000006.11",
  "7"  = "NC_000007.13",
  "8"  = "NC_000008.10",
  "9"  = "NC_000009.11",
  "10" = "NC_000010.10",
  "11" = "NC_000011.9",
  "12" = "NC_000012.11",
  "13" = "NC_000013.10",
  "14" = "NC_000014.8",
  "15" = "NC_000015.9",
  "16" = "NC_000016.9",
  "17" = "NC_000017.10",
  "18" = "NC_000018.9",
  "19" = "NC_000019.9",
  "20" = "NC_000020.10",
  "21" = "NC_000021.8",
  "22" = "NC_000022.10",
  "X"  = "NC_000023.10",
  "Y"  = "NC_000024.9",
  "MT" = "NC_012920.1"
)

seqlevels(txdb)  # should include NC_000001.10, NC_000012.11, etc.
# seqlevelsStyle(txdb) <- "NCBI"  # optional, matches RefSeq naming

# Make an header for the data.frame "myIntervals" containing
# the coordinates files
header <- c("Chromosome", "Start", "End")

# 1. Map TXID -> TXNAME (remove version suffix)
tx_map <- select(txdb, keys = keys(txdb, "TXID"), columns = "TXNAME", keytype = "TXID")
tx_map$TXNAME <- sub("\\..*$", "", tx_map$TXNAME)
# Exons
exons_by_tx <- exonsBy(txdb, by="tx", use.names=TRUE)
exons_flat <- unlist(exons_by_tx)
exons_flat$tx_id <- sub("\\..*$", "", names(exons_flat))

# Introns
introns_by_tx <- intronsByTranscript(txdb, use.names=TRUE)
introns_flat <- unlist(introns_by_tx)
introns_flat$tx_id <- sub("\\..*$", "", names(introns_flat))
introns_df <- as.data.frame(introns_flat, row.names = NULL)

# Add intron_rank per transcript, ordering by strand
introns_df <- introns_df %>%
  group_by(tx_id) %>%
  arrange(if_else(strand == "+", start, -start), .by_group = TRUE) %>%
  mutate(intron_rank = row_number()) %>%
  ungroup()

# Rebuild GRanges with intron_rank
introns_flat <- GRanges(
  seqnames = introns_df$seqnames,
  ranges   = IRanges(start = introns_df$start, end = introns_df$end),
  strand   = introns_df$strand,
  tx_id    = introns_df$tx_id,
  intron_rank = introns_df$intron_rank
)

## Functions
# annotate regions
annotate_region <- function(chrom, pos, tx_id) {
  
  if (is.na(chrom) || is.na(pos) || is.na(tx_id))
    return(NA_character_)
  
  # Map chromosome number to NC_ accession
  if (chrom %in% names(chrom_map)) {
    chrom <- chrom_map[chrom]
  } else {
    stop("Chromosome not recognized in map")
  }
  
  # Normalize transcript ID (strip version)
  tx_id <- sub("\\..*$", "", tx_id)
  
  # Build GRanges
  gr <- GRanges(seqnames = chrom, ranges = IRanges(pos, pos))
  
  # Subset exons and introns for the transcript
  ex_tx <- exons_flat[exons_flat$tx_id == tx_id]
  in_tx <- introns_flat[introns_flat$tx_id == tx_id]
  
  # Exon overlap
  hit_exon <- findOverlaps(gr, ex_tx)
  if (length(hit_exon) > 0) {
    rank <- ex_tx$exon_rank[subjectHits(hit_exon)][1]
    return(paste0("exon_", rank))
  }
  
  # Intron overlap
  hit_intron <- findOverlaps(gr, in_tx)
  if (length(hit_intron) > 0) {
    rank <- in_tx$intron_rank[subjectHits(hit_intron)][1]
    return(paste0("intron_", rank))
  }
  
  # Otherwise
  return("intergenic")
}

###To Create a matrix for comparison between more than 1 dfs ####

new_df <- function(x){
  
  cols_to_retain <- c("SpliceJunction", "Junction_counts", "Intron_motif","GeneName","Event", "nExSkip", "transcriptID", "window_size", "JRPM",
                      "chr","Splice_site","AF","VD","DP","EFFECT_SNPEFF", "IMPACT_SNPEFF", "AA_CHANGE_SNPEFF",
                      "DS_AG","DS_AL","DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL") 
  x <- x %>% dplyr::select(all_of(cols_to_retain)) %>% 
    dplyr::mutate(JRPM = round(JRPM), 
                  `VAF%` = round(AF*100)) %>%
    dplyr::filter(`VAF%` >= 5) %>%
    dplyr::filter(VD >= 10 & DP >= 50) %>%
    dplyr::mutate(SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL = 
                    paste(SpliceJunction, GeneName, Intron_motif, Event, nExSkip, transcriptID, window_size,
                          chr, Splice_site, EFFECT_SNPEFF, IMPACT_SNPEFF, AA_CHANGE_SNPEFF, 
                          DS_AG, DS_AL, DS_DG, DS_DL, DP_AG, DP_AL, DP_DG, DP_DL,
                          sep = "__"),
                  .before = SpliceJunction) %>%
    dplyr::select(-`AF`) %>%
    dplyr::rename(JunctionCounts = Junction_counts)
  x
}

#Defining function to calculate stats (11) ## For comparing multiple datasets
calc_stat <- function(x){
  x1 <- x %>% remove_rownames() %>% 
    column_to_rownames(var = "SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL") %>%
    dplyr::select(starts_with("VAF")) %>%
    type_convert(.) %>%
    transmute(`#PatientsWithVarCall` = rowSums(!is.na(.)))
  
  x6 <- x %>% remove_rownames() %>%
    column_to_rownames(var = "SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL")
  x <- cbind(x6, x1)
}


## Reading files:
all_samples <- list.files(pattern = "*_output.tsv")

list_all_samples <- sapply(all_samples, read_tsv, simplify = F)

# Apply the function to remove empty/warning dataframes
cleaned_list <- BiocGenerics::Filter(function(df) !("WARNING - NO RESULTS FOUND!" %in% df$x), list_all_samples)
cleaned_list1 <- BiocGenerics::Filter(function(df) !("No overlapping variant found!" %in% colnames(df)), list_all_samples)

#Creating a df_list with equal number of columns:
shorterDF_list <- sapply(cleaned_list1, new_df, simplify = F) %>% type.convert()

#merging the list of dfs into a single df:
mergedDF <- shorterDF_list |>
  lapply(\(df) { df[] <- lapply(df, as.character); df }) |>
  bind_rows(.id = "id")
mergedDF <- unique(mergedDF) %>% type.convert()

#pivot_wider according to the IDs of dataframes
df_wider <- mergedDF %>%
  pivot_wider(
    id_cols =
      SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL,
    names_from = id,
    values_from = c("JunctionCounts", "JRPM", `VAF%`, "VD", "DP"),
    values_fn = list(
      Junction_counts = ~ mean(.x, na.rm = TRUE),
      JRPM            = ~ mean(.x, na.rm = TRUE),
      `VAF%`              = ~ mean(.x, na.rm = TRUE),
      VD              = ~ mean(.x, na.rm = TRUE),
      DP              = ~ mean(.x, na.rm = TRUE)
    ),
    names_vary = "slowest"
  )

#Calculating some stats of the variants data and how many times are these variants been called (# of Patients & runs)
df_wider %>% calc_stat() %>% arrange(desc(`#PatientsWithVarCall`)) -> final_stat

# Rearranging cols
final_stat1 <- final_stat %>% dplyr::select(`#PatientsWithVarCall`, everything())

final_stat1 %>% rownames_to_column(var = "SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL") -> final_stat3
finale <- final_stat3 %>% separate(SpliceJunction__GeneName__Intron_motif__Event__nExSkip__transcriptID__window_size__chr__Splice_site__EFFECT_SNPEFF__IMPACT_SNPEFF__AA_CHANGE_SNPEFF__DS_AG__DS_AL__DS_DG__DS_DL__DP_AG__DP_AL__DP_DG__DP_DL, 
                                  c("SpliceJunction", "GeneName", "Intron_motif", "Event", "nExSkip", "transcriptID" ,"window_size",
                                    "chr", "Splice_site", "EFFECT_SNPEFF", "IMPACT_SNPEFF", "AA_CHANGE_SNPEFF", 
                                    "DS_AG", "DS_AL", "DS_DG", "DS_DL", "DP_AG", "DP_AL", "DP_DG", "DP_DL"),sep = "__") %>% type.convert(.)

dp_cols <- c("DP_AG", "DP_AL", "DP_DG", "DP_DL")

finale <- finale %>%
  mutate(across(all_of(dp_cols), as.numeric))
fin <- finale %>%
  group_by(GeneName, chr, Splice_site) %>%
  arrange(window_size, .by_group = TRUE) %>%
  ungroup() %>%
  mutate(
    chr = as.character(chr),
    Splice_site = as.numeric(Splice_site)
  )

finale <- fin %>%
  rowwise() %>%
  dplyr::mutate(variant_region = annotate_region(chr, Splice_site, transcriptID), .after = Splice_site) %>%
  ungroup() %>%
  dplyr::mutate(
    across(
      c(DS_AG, DS_AL, DS_DG, DS_DL, DP_AG, DP_AL, DP_DG, DP_DL),
      ~ ifelse(.x %in% c("0.00", "."), NA, .x)))

vaf_cols <- grep("^VAF", names(finale), value = TRUE)

finale <- finale %>%
  type_convert() %>%
  group_by(chr, Splice_site, AA_CHANGE_SNPEFF) %>%
  mutate(
    `#PatientsWithVarCall` =
      sum(colSums(!is.na(across(all_of(vaf_cols)))) > 0)
  ) %>%
  ungroup()

files <- list.files(
  path = "./../../SpliceChaser",
  pattern = "\\.xlsx$",
  full.names = TRUE
)

splice_all <- read.xlsx(files)

splice_all <- splice_all %>%
  dplyr::mutate(SpliceJunction = paste(chr, start, sep = ":")) %>%
  dplyr::mutate(SpliceJunction = paste(SpliceJunction, stop, sep = "-")) %>%
  dplyr::select(SpliceJunction, `#PatientsWithVarCall`) %>%
  dplyr::rename(`#PatientsWithSpliceJunc` = `#PatientsWithVarCall`)

finale <- finale %>% left_join(splice_all) %>%
  dplyr::relocate(`#PatientsWithSpliceJunc`, .after = `#PatientsWithVarCall`) %>%
  dplyr::group_by(SpliceJunction, chr, Splice_site, GeneName, AA_CHANGE_SNPEFF) %>%
  unique() %>%
  ungroup() 


# Define DP columns
dp_cols <- c("DP_AG", "DP_AL", "DP_DG", "DP_DL")

# Filter
finale <- finale %>%
  mutate(across(all_of(dp_cols), as.numeric)) %>%  # ensure numeric
  dplyr::filter(
    if_any(all_of(dp_cols), ~ is.na(.) | abs(.) <= 25)
  )



#Set working directory to extract the base directory name
setwd("../../../.")

# Extract the folder name from the working directory
foldername <- basename(getwd())

# change working directory to where the final output file has to be stored
setwd("./SpliceTraceR/vardict/output/")

# Create a new workbook
wb <- createWorkbook()

# Add a worksheet to the workbook
addWorksheet(wb, "Sheet1")

# Get the column names
df <- finale %>% type_convert()

# All column names
cols <- colnames(df) %>% as.character()

# Columns to leave unchanged
cols_fixed <- cols[1:23]

# Columns to split (from 24 onward)
cols_split <- cols[24:length(cols)]

# Split at first underscore
spl <- strsplit(cols_split, "_", fixed = TRUE)

# Extract metric and sample
metric_split <- sapply(spl, `[`, 1)

sample_split <- sapply( spl, function(x) {
    sample <- paste(x[-1], collapse = "_")
    sub("_trimmed_output\\.tsv$", "", sample)})

# Combine fixed and split columns
metric_all <- c(cols_fixed, metric_split)
sample_all <- c(rep("", length(cols_fixed)), sample_split)  # keep first 22 empty in second header row



# Create workbook
wb <- createWorkbook()
addWorksheet(wb, "Sheet1")

header_style <- createStyle(
  textDecoration = "BOLD",
  valign = "center",
  halign = "center",
  wrapText = TRUE
)

# Write headers
writeData(wb, "Sheet1", t(metric_all), startRow = 1, colNames = FALSE)
writeData(wb, "Sheet1", t(sample_all), startRow = 2, colNames = FALSE)
addStyle(wb, "Sheet1", header_style, rows = 1:2, cols = 1:length(cols), gridExpand = TRUE)

# Write data
writeData(wb, "Sheet1", df, startRow = 3, colNames = FALSE, rowNames = FALSE)

# Conditional formatting
for (i in seq_along(cols)) {
  # #Patients → blue font
  if (grepl("^#Patients", cols[i])) {
    patient_style <- createStyle(fontColour = "blue")
    addStyle(
      wb, "Sheet1",
      patient_style,
      rows = 3:(nrow(df) + 2),
      cols = i,
      gridExpand = TRUE
    )
  }
}

# Identify columns starting with JunctionCounts (from col 22 onward)
junction_cols <- which(cols %in% cols[23:length(cols)] & grepl("^JunctionCounts", cols))

# Apply alternating colors every 5th column
colors <- c("#FFFF99", "#FFCC99")  # light yellow, light orange (alternate)
for (j in seq_along(junction_cols)) {
  col_index <- junction_cols[j]
  color_index <- ((j - 1) %% 2) + 1  # alternate between 1 and 2
  style <- createStyle(fgFill = colors[color_index])
  addStyle(
    wb, "Sheet1",
    style,
    rows = 3:(nrow(df) + 2),
    cols = col_index,
    gridExpand = TRUE
  )
}

# Save the workbook to a file

saveWorkbook(wb, paste0(foldername, "_population_summary_SpliceTraceR_Vardict.xlsx"), overwrite = TRUE)


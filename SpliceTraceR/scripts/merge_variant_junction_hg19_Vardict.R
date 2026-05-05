##########################################VARDICT###########################################################################
library(dplyr)
library(tidyr)

# Function to normalize chromosome names
normalize_chromosome <- function(chromosome) {
  chrom <- gsub("^chr", "", chromosome)
  return(chrom)
}

# Updated function to check overlap with dynamic hws from BED file
check_overlap <- function(vcf_row, bed_row) {
  vcf_chrom <- normalize_chromosome(as.character(vcf_row[1]))
  vcf_pos <- as.numeric(vcf_row[2])
  
  bed_chrom <- normalize_chromosome(as.character(bed_row[1]))
  bed_start <- as.numeric(bed_row[2])
  bed_end <- as.numeric(bed_row[3])
  half_ws <- as.numeric(bed_row[11])  # Use hws from the 11th column
  
  extended_start <- bed_start + 1 - half_ws
  extended_end <- bed_end + half_ws
  
  return(vcf_chrom == bed_chrom && vcf_pos >= extended_start && vcf_pos <= extended_end)
}

### split col 8 for additional annotations
split_info_column <- function(info_column) {
  parsed_info <- lapply(info_column, function(entry) {
    fields <- unlist(strsplit(entry, ";"))
    
    key_vals <- lapply(fields, function(field) {
      if (grepl("=", field)) {
        kv <- unlist(strsplit(field, "=", fixed = TRUE))
        
        # Special handling for SpliceAI
        if (kv[1] == "SpliceAI") {
          spliceai_parts <- unlist(strsplit(kv[2], "\\|"))
          names(spliceai_parts) <- c("Alternate_allele", "Gene_symbol",
                                     "DS_AG", "DS_AL", "DS_DG", "DS_DL",
                                     "DP_AG", "DP_AL", "DP_DG", "DP_DL")[1:length(spliceai_parts)]
          return(as.list(spliceai_parts))
        } else {
          return(setNames(list(kv[2]), kv[1]))
        }
      } else {
        return(setNames(list(TRUE), field))
      }
    })
    
    # Combine into one named list
    as.data.frame(as.list(do.call(c, key_vals)), stringsAsFactors = FALSE)
  })
  
  # Bind all rows and fill missing fields
  result_df <- bind_rows(parsed_info)
  
  # Ensure logicals are filled correctly
  result_df <- result_df %>%
    mutate(across(where(is.logical), ~replace_na(.x, FALSE))) %>%
    dplyr::select(any_of(c("TYPE", "EFFECT_SNPEFF", "IMPACT_SNPEFF", "AA_CHANGE_SNPEFF", "COSMIC_CNT",
                           "gnomAD_percent", "Alternate_allele", "Gene_symbol",
                           "DS_AG", "DS_AL", "DS_DG", "DS_DL",
                           "DP_AG", "DP_AL", "DP_DG", "DP_DL")))
  
  return(result_df)
}

### split col 9 and 10 from vcf to get additional annots
split_vcf_format_column <- function(vcf_data) {
  format_column <- vcf_data[, 9]
  sample_column <- vcf_data[, 10]
  
  format_keys_list <- strsplit(format_column, ":")
  sample_values_list <- strsplit(sample_column, ":")
  
  expanded_format <- mapply(function(keys, values) {
    # Handle missing values
    if (length(values) == 1 && values %in% c(".", "", NA)) {
      values <- rep(NA, length(keys))
    }
    
    # Pad or trim values
    if (length(values) < length(keys)) {
      values <- c(values, rep(NA, length(keys) - length(values)))
    } else if (length(values) > length(keys)) {
      values <- values[1:length(keys)]
    }
    
    # Create named list
    values_named <- setNames(as.list(values), keys)
    as.data.frame(values_named, stringsAsFactors = FALSE)
  }, format_keys_list, sample_values_list, SIMPLIFY = FALSE)
  
  # dplyr's bind_rows fills in missing cols
  expanded_format_df <- bind_rows(expanded_format)
  
  # Combine original VCF without V8/V9 with new format columns
  vcf_combined <- cbind(vcf_data[, -c(8, 9)], expanded_format_df)
  
  return(vcf_combined)
}

# Updated function to process files with dynamic hws
process_files <- function(vcf_file, bed_file, output_file) {
  vcf_data <- read.table(vcf_file, header = FALSE, stringsAsFactors = FALSE)
  bed_data <- read.table(bed_file, header = FALSE, stringsAsFactors = FALSE)
  
  info_split <- split_info_column(vcf_data[, 8])
  vcf_format_split <- split_vcf_format_column(vcf_data)
  
  # Remove original INFO and FORMAT columns (V8 and V9)
  vcf_data_combined <- cbind(vcf_data[, -c(8, 9)], info_split, vcf_format_split)
  
  # Ensure input files are non-empty
  if (nrow(vcf_data_combined) == 0 || nrow(bed_data) == 0) {
    write.table(
      data.frame("No overlapping variant found!"), 
      file = output_file, 
      row.names = FALSE, 
      col.names = FALSE, 
      quote = FALSE
    )
    return()
  }
  
  # Split the INFO column of the VCF file
  vcf_data_combined <- split_vcf_format_column(vcf_data_combined)
  
  # Initialize an empty data frame to store the results
  output_data <- data.frame()
  
  # Loop through each VCF row and check for overlap with the BED file
  for (i in 1:nrow(vcf_data_combined)) {
    vcf_row <- vcf_data_combined[i, ]
    
    # Check if the variant overlaps with any of the BED regions
    for (j in 1:nrow(bed_data)) {
      bed_row <- bed_data[j, ]
      
      if (check_overlap(vcf_row, bed_row)) {
        # If overlap found, combine BED and VCF row and add to output_data
        combined_row <- cbind(bed_row, vcf_row)
        output_data <- dplyr::bind_rows(output_data, combined_row)
      }
    }
  }
  # Remove the first three columns
  output_data <- output_data[, -(1:3)]
  
  # Assign the final column names (adjusted to match the remaining columns after removal)
  output_data <- output_data %>%
    dplyr::rename(
      SpliceJunction = V4...4,
      Junction_counts = V5...5,
      read_strand = V6...6,
      Intron_motif = V7...7,
      GeneName = V8,
      Event = V9,
      JRPM = V10...10,
      nExSkip = V11,
      transcriptID = V12,
      window_size = V13,
      chr = V1...14,
      Splice_site = V2...15,
      ID = V3...16,
      REF = V4...17,
      ALT = V5...18,
      QUALITY = V6...19,
      FILTER = V7...20
    ) %>%
    dplyr::select(
      -any_of(c(
        "V1.1", "V2.1", "V3.1", "V4.1", "V5.1", "V6.1", "V7.1", "V10...44",
        "Insertion", "SNV", "Deletion", "Complex",
        "AD", "RD", "ALD", "FT", "FILTER", "QUALITY"
      ))
    )%>% 
    dplyr::relocate(AF, VD, DP, GT, .before = ID)
  
  # Write the result to the output file
  if (nrow(output_data) > 0) {
    write.table(
      output_data, 
      file = output_file, 
      row.names = F, 
      col.names = T, 
      sep = "\t", 
      quote = F
    )
  } else {
    write.table(
      data.frame("No overlapping variant found!"), 
      file = output_file, 
      row.names = F, 
      col.names = T, 
      quote = F
    )
  }
}


# Directory containing files
input_dir <- "./vardict/"
output_dir <- "./vardict/output/"

bed_files <- list.files(input_dir, pattern = "temp_bed\\.tsv$", full.names = TRUE)
vcf_files <- list.files(input_dir, pattern = "SpAI_temp_vcf_no_header\\.tsv$", full.names = TRUE)

# Main processing loop
for (bed_file in bed_files) {
  base_name <- gsub("_temp_bed\\.tsv$", "", basename(bed_file))
  vcf_file <- file.path(input_dir, paste0(base_name, "_overlapping_regions_sorted.SpAI_temp_vcf_no_header.tsv"))
  
  if (file.exists(vcf_file)) {
    output_file <- file.path(output_dir, paste0(base_name, "_output.tsv"))
    if (file.info(vcf_file)$size == 0) {
      write.table("No overlapping variant found!", file = output_file, row.names = FALSE, col.names = FALSE, quote = FALSE)
      cat("Processed (empty VCF):", base_name, "\n")
    } else {
      process_files(vcf_file, bed_file, output_file)
      cat("Processed:", base_name, "\n")
    }
  } else {
    cat("VCF file not found for BED file:", bed_file, "\n")
  }
}



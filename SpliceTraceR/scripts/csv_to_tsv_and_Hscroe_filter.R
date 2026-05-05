rm(list=ls())

## load library
library(pacman)
p_load("tidyverse", "dplyr", "stringr")

## load library
library(pacman)

p_load("tidyverse", 
       "Biostrings", 
       "BSgenome.Hsapiens.UCSC.hg19", 
       "dplyr", 
       "stringr",
       "randomForest",
       "DT", "ggplot2", "data.table", "cutpointr")

pacman::p_load(readxl, tidyverse, xlsx, data.table, dplyr, purrr, matrixStats, ggplot2, openxlsx, magrittr, gapminder)


## list files
files <- list.files(path="./SpliceChaser/", pattern=".csv", full.names = T)
goi <- read.xlsx("./database/Splice_GOI.xlsx")


for(k in 1:length(files)) {
  
  # reading in file
  dat <- read.csv(files[k], sep=",", header=T, stringsAsFactors = F)
  
  ## extract id
  # id1 <- str_extract(basename(files[k]), "^[^_]+(?:_[^_]+)*?_trimmed")
  # id <- gsub("_trimmed|X__", "", id1)
  id1 <- str_extract(basename(files[k]), "[a-zA-Z0-9-_\\.]+.csv")
  id <- gsub("_Shannon_score.csv", "", id1)
  
  print(paste("processing ...  ", id, sep=""))
  
  
  dat1 <- dat %>%
    dplyr::filter(unique_count >= 15) %>%
    dplyr:: filter(
      grepl("^del", delEx) |
        between(suppressWarnings(as.numeric(nExSkip)), 1, 3)) %>%
    dplyr::filter(!(normalJunction == "normal" & !is.na(GTExFraction))) %>%
    dplyr::filter(geneName %in% goi$GeneNames) %>%
    dplyr::filter(H_start >= 2.67 & H_end >= 2.67) %>%
    dplyr::relocate(startAnno, stopAnno, .after = readStrand) %>%
    dplyr::relocate(JRPM, exon, .after = stop) %>%
    dplyr::relocate(nExSkip, .after = readStrand)
  
  write_tsv(dat1, file=paste("./SpliceChaser/", id,".tsv", sep=""), col_names = F)
  
}


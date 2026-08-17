setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse", "openxlsx")
sapply(pkgs, require, character.only = TRUE)

# Load data

metadata_crc <- openxlsx::read.xlsx("CRC/data/metadata_table.xlsx", startRow = 2, colNames = TRUE)

metadata_crc <- metadata_crc %>% 
  dplyr::select(Sample.ID,
                DNA.Tumor.Sample.Barcode,
                RNA.Tumor.Sample.Barcode,
                Tumour.Stage,
                Recurrence.free.survival.days,
                Recurrence,
                Overall.survival.days,
                Vital.Status,
                MSI.Status)

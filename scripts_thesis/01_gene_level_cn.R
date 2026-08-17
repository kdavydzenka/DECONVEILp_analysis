setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/CRC/")

pkgs <- c("tidyverse", "ggplot2", "GenomicRanges", "biomaRt", "Homo.sapiens", "org.Hs.eg.db", "AnnotationHub")
sapply(pkgs, require, character.only = TRUE)

input_dir <- "seg_files"

seg_files <- list.files(input_dir, pattern = "\\.seg$", full.names = TRUE)

# Load gene annotation data using AnnotationHub
ah <- AnnotationHub()
query(ah, c("Gencode", "gff", "human"))
gc <- ah[["AH49556"]] 

gene_data_list <- list()

# Iterate over all SEG files
for (file in seg_files) {
  # Extract sample ID from file name
  sample_id <- gsub(".*/|\\.seg$", "", file)
  
  cnv_seg <- read.table(file, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  gr <- GRanges(seqnames = cnv_seg$Chromosome, 
                ranges = IRanges(start = cnv_seg$Start, end = cnv_seg$End))
  
  # Find overlaps between CNV segments and gene annotation
  overlaps <- findOverlaps(gr, gc)
  genes <- extractList(gc$gene_name, as(overlaps, "List"))
  genes <- unstrsplit(unique(genes), sep = ";")
  
  # Create annotation data frame
  cnv_annotation <- data.frame(chr = seqnames(gr),
                               range = paste(start(gr), end(gr), sep = "-"),
                               gene = genes)
  
  # Merge SEG data with gene annotations
  cnv_seg$range <- paste(cnv_seg$Start, cnv_seg$End, sep = "-")
  cnv_anno <- merge(cnv_seg, cnv_annotation, by = "range") %>%
    as_tibble() %>%
    dplyr::select(chr, Start, End, range, Segment_Mean, gene, Sample)
  
  # Split delimited gene strings into new rows
  cnv_anno <- cnv_anno %>%
    dplyr::mutate(GeneID = strsplit(as.character(gene), ";")) %>%
    tidyr::unnest(GeneID) %>%
    dplyr::select(-gene)
  
  # Aggregate gene-level copy number
  cnv_gene_level <- cnv_anno %>%
    group_by(GeneID) %>%
    summarise(!!sample_id := mean(Segment_Mean, na.rm = TRUE))
  
  # Store in list
  gene_data_list[[sample_id]] <- cnv_gene_level
}

merged_gene_data <- Reduce(function(x, y) merge(x, y, by = "GeneID", all = TRUE), gene_data_list)

saveRDS(merged_gene_data, file = "gene_level_cn_all.RDS")

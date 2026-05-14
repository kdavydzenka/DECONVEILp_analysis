setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/CRC/")

pkgs <- c("dplyr", "tidyr", "biomaRt", "org.Hs.eg.db")
sapply(pkgs, require, character.only = TRUE)

counts <- read.table("mrna/CRC.SW.mRNA.symbol.count.txt", header = TRUE, sep = "\t")
metadata <- read.table("mrna/metadata.txt", header = TRUE, sep = "\t")

# Select matched tumor-normal samples

col_names <- colnames(counts)
gene_id <- counts$SYMBOL

sample_ids <- unique(sub("\\.[NT]$", "", col_names))

matched_samples <- sample_ids[sapply(sample_ids, function(id) {
  any(grepl(paste0("^", id, "\\.N$"), col_names)) &&
    any(grepl(paste0("^", id, "\\.T$"), col_names))
})]

selected_columns <- col_names[grepl(paste0("^(", paste(matched_samples, collapse = "|"), ")\\.[NT]$"), col_names)]

filtered_counts <- counts[, selected_columns]
colnames_filtered_counts <- colnames(filtered_counts)

normal_cols <- sort(colnames_filtered_counts[grepl("\\.N$", colnames_filtered_counts)])
tumor_cols <- sort(colnames_filtered_counts[grepl("\\.T$", colnames_filtered_counts)]) 

ordered_columns <- c(normal_cols, tumor_cols)
final_counts <- filtered_counts[, ordered_columns]
gene_id <- as.data.frame(gene_id)
final_counts <- cbind(gene_id, final_counts)

sample_ids <- setdiff(colnames(final_counts), c("gene_id"))

saveRDS(final_counts, file = "mrna/rna_counts.RDS")
saveRDS(sample_ids, file = "mrna/sample_ids.RDS")
write.table(sample_ids, file = "mrna/sample_ids.txt", sep = "\t", row.names = FALSE, quote = FALSE)


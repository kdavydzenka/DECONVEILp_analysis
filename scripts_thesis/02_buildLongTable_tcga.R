setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis/")
pkgs <- c("tidyverse", "DESeq2", "openxlsx", "edgeR", "readr")
sapply(pkgs, require, character.only = TRUE)

# Load data
rna_tum <- readRDS("TCGA/UCEC/rna_tumor.rds")
cnv_tum <- readRDS("TCGA/UCEC/cnv_tumor.rds")

oncokb <- read_tsv("TCGA/oncokb_cancerGeneList.tsv")

colnames(rna_tum) <- make.unique(substr(colnames(rna_tum), 1, 16))


# Helper: align RNA & CNV 

align_rna_cnv <- function(rna_mat, cnv_mat) {
  common_samples <- intersect(colnames(rna_mat), colnames(cnv_mat))
  rna_mat <- rna_mat[, common_samples, drop = FALSE]
  cnv_mat <- cnv_mat[, common_samples, drop = FALSE]
  
  common_genes <- intersect(rownames(rna_mat), rownames(cnv_mat))
  rna_mat <- rna_mat[common_genes, , drop = FALSE]
  cnv_mat <- cnv_mat[common_genes, , drop = FALSE]

  stopifnot(identical(colnames(rna_mat), colnames(cnv_mat)))
  stopifnot(identical(rownames(rna_mat), rownames(cnv_mat)))
  
  list(rna = rna_mat, cnv = cnv_mat)
}

# Align 
aligned <- align_rna_cnv(rna_tum, cnv_tum)

rna <- aligned$rna
cnv <- aligned$cnv

# Ensure RNA and CNV share the same genes in the final matrices
common_genes_final <- intersect(rownames(rna), rownames(cnv))

rna <- rna[common_genes_final, , drop = FALSE]
cnv <- cnv[common_genes_final, , drop = FALSE]

# Keep subtype labels for downstream analyses
meta <- c(
  rep("UCEC", ncol(rna))
)

names(meta) <- colnames(rna)
meta <- as.data.frame(meta)
colnames(meta) <- "subtype"

# Load purity data

purity <- read.xlsx("TCGA/purity_TCGA.xlsx")
colnames(purity) <- as.character(unlist(purity[2, ]))
purity <- purity[-(1:6), ]

# Keep only specific cancer type...
purity <- purity[, !is.na(colnames(purity))]

purity_s <- purity %>%
  dplyr::filter(`Cancer type` %in% c("UCEC")) %>%
  dplyr::mutate(
    CPE = suppressWarnings(as.numeric(CPE))
  ) %>%
  dplyr::filter(is.finite(CPE)) %>%   # removes NA, NaN, Inf, -Inf
  dplyr::select(`Sample ID`, `Cancer type`, CPE)

common_samples <- Reduce(
  intersect,
  list(
    purity_s$`Sample ID`,
    colnames(rna),
    colnames(cnv),
    rownames(meta)
  )
)

rna_aligned <- rna[, common_samples, drop = FALSE]
cnv_aligned <- cnv[, common_samples, drop = FALSE]

# Purity: keep only common_samples and order them the same way
purity_aligned <- purity_s %>%
  filter(`Sample ID` %in% common_samples) %>%
  arrange(match(`Sample ID`, common_samples))

# Metadata: same
meta_aligned <- meta[rownames(meta) %in% common_samples, , drop = FALSE]
meta_aligned <- meta_aligned[colnames(rna_aligned), , drop = FALSE]

# Select only OncoKB panel genes

# genes to keep
#drivers <- oncokb$`Hugo Symbol`

# subset rows by gene names
#rna_selected <- rna_aligned[rownames(rna_aligned) %in% drivers, ]
#cnv_selected <- cnv_aligned[rownames(cnv_aligned) %in% drivers, ]

# Low expression Gene filtering
counts <- rna_aligned
cpm_mat <- cpm(counts)
keep <- rowSums(cpm_mat > 1) >= (0.1 * ncol(counts))
rna_selected <- counts[keep, ]

# Low variance filtering - lowest 25% variance genes

#gene_var <- apply(rna_filtered, 1, var)
#cutoff <- quantile(gene_var, 0.25)
#rna_filtered <- rna_filtered[gene_var > cutoff, ]

#sum(is.na(rownames(rna_filtered)))

common_genes <- intersect(rownames(rna_selected),rownames(cnv_aligned))

length(common_genes)

rna_final <- rna_selected[common_genes, , drop = FALSE]
cnv_final <- cnv_aligned[common_genes, , drop = FALSE]

stopifnot(
  identical(colnames(rna_final), colnames(cnv_final)),
  identical(rownames(rna_final), rownames(cnv_final))
)


# Prepare data for long format table

purity <- purity_s %>%
  dplyr::rename(sampleID = `Sample ID`,
                subtype = `Cancer type`,
                purity = CPE) 

meta <- meta_aligned %>% 
  dplyr::mutate(sampleID = rownames(meta_aligned))

meta <- meta %>%
  dplyr::left_join(purity, by = c("sampleID", "subtype"))

# Compute size factors (DESeq2)

#rna_final <- rna_selected
#cnv_final <- cnv_aligned

coldata <- data.frame(
  row.names = colnames(rna_final)
)

dds <- DESeqDataSetFromMatrix(
  countData = rna_final,
  colData   = coldata,
  design    = ~ 1
)

dds <- estimateSizeFactors(dds)

sf <- sizeFactors(dds)

sf_df <- tibble(
  sampleID = names(sf),
  sf = as.numeric(sf)
)

# Build long tables (gene x sample rows)

counts_long <- as.data.frame(rna_final) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sampleID", values_to = "expr")

cnv_final[cnv_final > 10] <- 10

cn_long <- as.data.frame(cnv_final) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sampleID", values_to = "copies")


df_long_de <- counts_long %>%
  inner_join(cn_long, by = c("gene", "sampleID")) %>%
  left_join(meta,  by = "sampleID") %>%
  left_join(sf_df, by = "sampleID") %>%
  mutate(
    expr = as.integer(expr),
    copies = as.numeric(copies),
    purity = as.numeric(purity),
    sf = as.numeric(sf),
    
  ) %>%
  filter(!is.na(purity) & !is.na(sf))


df_long_de <- df_long_de %>%
  dplyr::mutate(subtype = factor(subtype, levels = c("UCEC")))

#write.csv(df_long_de, file = "TCGA/lung_joint_long_de.csv", row.names = FALSE)

write.csv(df_long_de, file = "TCGA/test_cancer_types/ucec_long.csv", row.names = FALSE)



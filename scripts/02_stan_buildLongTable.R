setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse",  "openxlsx", "DESeq2")
sapply(pkgs, require, character.only = TRUE)

### Load data ###

#counts <- readRDS("data/mrna/rna_counts.RDS") %>% 
  #tibble::column_to_rownames(var = "gene_id")

#counts <- counts[, grep("\\.T$", colnames(counts))]

#cn <- readRDS("data/cn/gene_level_cn_filt.RDS") %>% 
  #tibble::column_to_rownames(var = "GeneID")

counts <- read.csv("CRC/data/deconveil_test/rna.csv") %>% 
  tibble::column_to_rownames(var = "X")

cn <- read.csv("CRC/data/deconveil_test/cnv.csv") %>% 
  tibble::column_to_rownames(var = "X")

sample_ids <- read.table("CRC/data/sampleIDs.txt", header = TRUE, sep = "\t")
sample_ids$sampleID <- gsub("-", ".", sample_ids$sampleID)

sample_ids$sampleID <- sub("B$", "", sample_ids$sampleID)
colnames(cn) <- sub("B$", "", colnames(cn))

common_ids <- intersect(sample_ids$sampleID, colnames(counts))
counts <- counts[, common_ids, drop = FALSE]
cn  <- cn[, common_ids, drop = FALSE]

purity <- read.csv("CRC/data/cn/purityploidy.txt", sep = '\t') %>% 
  dplyr::select(sample, purity, ploidy) %>% 
  na.omit()

purity$sample <- gsub("-", ".", purity$sample)

drivers <- read.xlsx("CRC/data/crc_driver_genes.xlsx")
colnames(drivers) <- as.character(unlist(drivers[5, ]))
drivers <- drivers[-(1:6), ]
gene_drivers_list <- drivers$`Gene name`

### Align genes and samples ###

common_rows <- intersect(rownames(counts), rownames(cn))
counts <- counts[common_rows, , drop = FALSE]
cn <- cn[common_rows, , drop = FALSE]

common_cols <- intersect(colnames(counts), purity$sample)

counts <- counts[, common_cols, drop = FALSE]
cn <- cn[, common_cols, drop = FALSE]

genes_keep <- rowMeans(counts) >= 2000
counts <- counts[genes_keep , drop = FALSE]

keep <- rowSums(counts >= 10) >= 50
counts_filt <- counts[keep, ]

meta_info <- read.xlsx("CRC/data/metadata_table.xlsx")
colnames(meta_info) <- as.character(unlist(meta_info[1, ]))
meta_info <- meta_info[-1, ]

meta_info <- meta_info %>% 
  dplyr::select(`RNA Tumor Sample Barcode`, 
                `MSI Status`)

meta_filt <- meta_info[meta_info$`RNA Tumor Sample Barcode` %in% colnames(counts), ]
meta <- meta_filt %>% 
  dplyr::rename(sampleID = `RNA Tumor Sample Barcode`,
                `MSI status` = `MSI Status`)

purity <- purity %>%
  dplyr::rename(sampleID = sample) %>% 
  dplyr::filter(sampleID %in% common_cols)

meta <- meta %>%
  dplyr::left_join(purity, by = "sampleID")

# Compute size factors (DESeq2)

common_rows <- intersect(rownames(counts_filt), rownames(cn))
counts <- counts_filt[common_rows, , drop = FALSE]
cn <- cn[common_rows, , drop = FALSE]

coldata <- data.frame(
  row.names = colnames(counts)
)

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = coldata,
  design    = ~ 1
)

dds <- estimateSizeFactors(dds)

sf <- sizeFactors(dds)

sf_df <- tibble(
  sampleID = names(sf),
  sf = as.numeric(sf)
)

# Filter genes - keep only selected driver genes
cn_int <- round(cn)

#genes_keep <- rowSums(counts) >= 100
#counts <- counts[gene_drivers_list, , drop = FALSE]

common_rows <- intersect(rownames(counts), rownames(cn_int))
counts <- counts[common_rows, , drop = FALSE]
cn_int <- cn_int[common_rows, , drop = FALSE]

# Filter samples with purity >30%

#meta <- meta %>%
  #dplyr::filter(purity >= 0.3)

#counts <- counts[, meta$sampleID]
#cn_int  <- cn_int[, meta$sampleID]


# Build long tables (gene x sample rows)

counts_long <- as.data.frame(counts) %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(-gene, names_to = "sampleID", values_to = "expr")

cn_long <- as.data.frame(cn_int) %>%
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
    #stroma = 1 - purity,
    sf = as.numeric(sf),
    
    #eup_dev_cancer = (copies - 2) / 2,
    #eup_equiv_cancer = copies / 2,
    #eup_equiv_centered = eup_equiv_cancer - 1
  ) %>%
  filter(!is.na(purity) & !is.na(sf))

df_long_de <- df_long_de %>%
  mutate(copies = pmin(copies, 8))

#df_long <- counts_long %>%
  #inner_join(cn_long, by = c("gene", "sample")) %>%
  #left_join(meta, by = "sample") %>%
  #left_join(sf_df, by = "sample") %>%
  #mutate(
    #expr = as.integer(expr),
    # If you have separate tumor-cell CN (cancer_copies), use it here.
    # Otherwise, fall back to copies.
    #cancer_copies = if ("cancer_copies" %in% names(.)) cancer_copies else copies,
    #eup_dev_cancer = (copies - 2) / 2,
    #eup_equiv_cancer = eup_dev_cancer + 1
  #)

df_long_de <- df_long_de %>%
  dplyr::rename(subtype = `MSI status`) %>% 
  dplyr::mutate(subtype = factor(subtype, levels = c("MSS", "MSI")))

# Split into per-gene nested list (one data.frame per gene)

#gene_tables <- df_long %>%
  #group_by(gene) %>%
  #tidyr::nest() %>%
  #ungroup()

# gene_tables$data[[i]] is the per-gene input dataframe you pass to Python/Stan
# Example:
# gene_tables$data[[1]] %>% dplyr::select(sample, expr, copies, purity, stroma, sf, covar, eup_dev_cancer, eup_equiv_cancer)

write.csv(df_long_de, file = "CRC/data/stan_model_test/crc_joint_long_de_cohort.csv", row.names = FALSE)


### Plot distribution of purity and ploidy by MSI status ###

meta_long <- meta %>%
  select(purity, ploidy, `MSI status`) %>%
  pivot_longer(
    cols = c(purity, ploidy),
    names_to = "variable",
    values_to = "value"
  )

p_hist <- ggplot(meta_long, aes(x = value, fill = `MSI status`, color = `MSI status`)) +
  
  # Transparent histogram (density-scaled)
  geom_histogram(
    aes(y = after_stat(density)),
    bins = 10,
    alpha = 0.25,
    position = "identity"
  ) +
  facet_wrap(~ variable, scales = "free") +
  
  theme_minimal(base_size = 14) +
  
  labs(
    x = NULL,
    y = "Density",
    title = "Distribution of Purity and Ploidy by MSI Status"
  )

ggsave("plots/hist_purity_ploidy.png",
       plot = p_hist, dpi = 400, width = 10, height = 5)

genes_warn <- subset(crc_res_nb_de_drivers, fit_flag == "warn")

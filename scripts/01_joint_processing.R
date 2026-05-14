setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/CRC/")

pkgs <- c("tidyverse", "openxlsx", "reshape2")
sapply(pkgs, require, character.only = TRUE)

# Load data

cn <- readRDS("data/cn/gene_level_cn_all.RDS")
rna <- read.table("data/mrna/CRC.SW.mRNA.symbol.count.txt", header = TRUE, sep = "\t")

meta_info <- read.xlsx("data/meta_table.xlsx")
colnames(meta_info) <- as.character(unlist(meta_info[1, ]))
meta_info <- meta_info[-1, ]

meta_info <- meta_info %>% 
  dplyr::select(`Sample ID`, `DNA Tumor Sample Barcode`, `DNA Normal Sample Barcode`,
                `RNA Tumor Sample Barcode`, `RNA Normal Sample Barcode`,
                `Age group`, `Pre-Treated`, `Tumour Stage`, `MSI Status`,
                `iCMS Tumour`, `CRPS Tumour`)

meta_info_filt <- meta_info[meta_info$`RNA Tumor Sample Barcode` %in% colnames(rna), ]

cn <- cn %>%
  tibble::column_to_rownames(var = "GeneID")

#cn_transform <- 2 * 2^(cn)
#cn_round <- round(cn_transform)

rna <- rna %>%
  tibble::column_to_rownames(var = "SYMBOL")

rna_tum <- rna[, grepl("T$", colnames(rna))]

common_genes <- intersect(rownames(cn), rownames(rna_tum))

cn_tum  <- cn[common_genes, , drop = FALSE]
rna_tum <- rna_tum[common_genes, , drop = FALSE]

# Subtypes distribution

mss <- meta_info[meta_info$`MSI Status` == "MSS", ]
msi <- meta_info[meta_info$`MSI Status` == "MSI", ]

cn_tum_mss <- cn_tum[, colnames(cn_tum) %in% mss$`DNA Tumor Sample Barcode`]
cn_tum_msi <- cn_tum[, colnames(cn_tum) %in% msi$`DNA Tumor Sample Barcode`]

# Calculate mean CN for each gene across samples
cn_mean_mss <- rowMeans(cn_tum_mss, na.rm = TRUE)
cn_mean_msi <- rowMeans(cn_tum_msi, na.rm = TRUE)

cn_mean_df <- data.frame(
  Gene = rownames(cn_tum_mss),
  MSS = cn_mean_mss,
  MSI = cn_mean_msi
)

cn_mean_long <- melt(cn_mean_df, id.vars = "Gene", variable.name = "Group", value.name = "MeanCN")

hist <- ggplot(cn_mean_long, aes(x = MeanCN, fill = Group)) +
  geom_histogram(color = "black", bins = 10, alpha = 0.7) +
  facet_wrap(~ Group, ncol = 1, scales = "free_y") +
  labs(
    title = "Mean CN distribution - CRC",
    x = "Mean Copy Number",
    y = "Frequency"
  ) +
  theme_minimal()
hist

ggsave("plots/hist_cn_2.png", dpi = 500, width = 5.0, height = 7.0, plot = hist)


### Assign CN states to samples ###

#assign_cn_state <- function(cn_abs, gain_cn = 2.3, loss_cn = 1.7, neutral_band = 0.05) {
  #frac_gain <- colMeans(cn_abs >= gain_cn, na.rm = TRUE)
  #frac_loss <- colMeans(cn_abs <= loss_cn, na.rm = TRUE)
  
  #signed_burden <- frac_gain - frac_loss
  #total_fga     <- frac_gain + frac_loss
  
  #state <- ifelse(signed_burden >  neutral_band, "Gain",
                  #ifelse(signed_burden < -neutral_band, "Loss", "Neutral"))
  
  #data.frame(
    #sample = colnames(cn_abs),
    #frac_gain, frac_loss, total_fga, signed_burden,
    #CN_state = state,
    #row.names = NULL, check.names = FALSE
  #)
#}

#cn_states_abs <- assign_cn_state(cn_tum)
#head(cn_states_abs)


thr <- 0.3

fraction_gains  <- colMeans(cn_tum >  thr, na.rm = TRUE)
fraction_losses <- colMeans(cn_tum < -thr, na.rm = TRUE)

fga_df <- data.frame(
  sample = colnames(cn_tum),
  fraction_gains,
  fraction_losses,
  total_altered = fraction_gains + fraction_losses
)

hist(fga_df$fraction_losses, breaks = 10, main = "Fraction of genes with CNAs losses per sample")

fga_df$CN_state <- with(fga_df, ifelse(
  total_altered < 0.1, "Neutral",
  ifelse(fraction_gains > fraction_losses, "Gain", "Loss")
))


# Align rna_tum and cn_tum colnames

colnames(cn_tum) <- gsub("-", ".", colnames(cn_tum))

common_samples <- intersect(colnames(rna_tum), colnames(cn_tum))
rna_tum <- rna_tum[, common_samples, drop = FALSE]
cn_tum  <- cn_tum[, common_samples, drop = FALSE]

all(colnames(rna_tum) == colnames(cn_tum))

meta <- meta_info_filt[meta_info_filt$`RNA Tumor Sample Barcode` %in% common_samples, ]
meta <- meta %>% 
  dplyr::select(`RNA Tumor Sample Barcode`, `MSI Status`) %>% 
  dplyr::rename(SampleID = `RNA Tumor Sample Barcode`)

### Assign CN states to samples ###

#assign_cn_state <- function(cn_abs, gain_cn = 2.3, loss_cn = 1.7, neutral_band = 0.05) {
#frac_gain <- colMeans(cn_abs >= gain_cn, na.rm = TRUE)
#frac_loss <- colMeans(cn_abs <= loss_cn, na.rm = TRUE)

#signed_burden <- frac_gain - frac_loss
#total_fga     <- frac_gain + frac_loss

#state <- ifelse(signed_burden >  neutral_band, "Gain",
#ifelse(signed_burden < -neutral_band, "Loss", "Neutral"))

#data.frame(
#sample = colnames(cn_abs),
#frac_gain, frac_loss, total_fga, signed_burden,
#CN_state = state,
#row.names = NULL, check.names = FALSE
#)
#}

#cn_states_abs <- assign_cn_state(cn_tum)
#head(cn_states_abs)


thr <- 0.3

fraction_gains  <- colMeans(cn_tum >  thr, na.rm = TRUE)
fraction_losses <- colMeans(cn_tum < -thr, na.rm = TRUE)

fga_df <- data.frame(
  sample = colnames(cn_tum),
  fraction_gains,
  fraction_losses,
  total_altered = fraction_gains + fraction_losses
)

hist(fga_df$total_altered, breaks = 10, main = "Fraction of genes altered per sample")

fga_df$CN_state <- with(fga_df, ifelse(
  total_altered < 0.1, "Neutral",
  ifelse(fraction_gains > fraction_losses, "Gain", "Loss")
))



fga_df$sample <- gsub("-", ".", fga_df$sample)
fga_df <- fga_df[fga_df$sample %in% common_samples, ]

cn_states <- fga_df %>% 
  dplyr::select(sample, CN_state) %>% 
  dplyr::rename(SampleID=sample)

metadata <- meta %>%
  left_join(cn_states, 
            by = c("SampleID"))
metadata <- metadata %>% 
  column_to_rownames(var = "SampleID") %>% 
  dplyr::rename(MSIstatus = `MSI Status`,
                CNstate = CN_state)

write.csv(rna_tum, file = "data/deconveil_test/rna.csv")
write.csv(cn_tum, file = "data/deconveil_test/cnv.csv")
write.csv(metadata, file = "data/deconveil_test/metadata.csv")



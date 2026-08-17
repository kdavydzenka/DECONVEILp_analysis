setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis/")

pkgs <- c("tidyverse", "forcats", "stringr", "scales", "patchwork", "ggtext", "glue", "ggrepel", "ggpubr")
sapply(pkgs, require, character.only = TRUE)

### Data preprocessin ###

base_dir <- "TCGA/results_interpretation"

files <- c(
  "skcm_thca_interp.csv",
  "prad_hnsc_interp.csv",
  "luad_lusc_interp.csv",
  "kirc_lihc_interp.csv",
  "gbm_lgg_interp.csv",
  "coad_read_interp.csv",
  "brca_ov_interp.csv"
)

class_colors <- c(
  "DSG" = "#90353B",        
  "DCG" = "#e27e00",       
  "HYPER" = "#00887D",     
  "Mixed" = "#9467BD",      
  "DIG" = "#C49C94",       
  "UNC-amb" = "#cac27e",
  "UNC-lowCN" = "gray"
)

data <- files %>%
  set_names() %>%
  map_dfr(
    ~ read_csv(file.path(base_dir, .x), show_col_types = FALSE),
    .id = "source_file"
  )


classes <- c("DSG", "DCG", "DIG", "HYPER", "Mixed", "UNC-amb")

dosage_stats <- data %>%
  select(gene, summary_label) %>%
  
  # Split by "|" first
  separate_rows(summary_label, sep = "\\|") %>%
  mutate(summary_label = str_trim(summary_label)) %>%
  
  # Keep only entries containing cancer:type annotations
  filter(str_detect(summary_label, ":")) %>%
  
  # Split multiple cancer annotations
  separate_rows(summary_label, sep = ",") %>%
  mutate(summary_label = str_trim(summary_label)) %>%
  
  # Extract cancer type and dosage class
  extract(
    summary_label,
    into = c("cancer_type", "dosage_class"),
    regex = "^([^:]+):(.+)$"
  ) %>%
  
  mutate(
    cancer_type = str_trim(cancer_type),
    dosage_class = str_trim(dosage_class)
  ) %>%
  
  filter(dosage_class %in% classes) %>%
  
  # Remove duplicated gene-cancer-class combinations
  distinct(gene, cancer_type, dosage_class) %>%
  
  # Count genes
  count(cancer_type, dosage_class, name = "n_genes") %>%
  
  group_by(cancer_type) %>%
  mutate(
    total_genes = sum(n_genes),
    proportion = n_genes / total_genes
  ) %>%
  ungroup() %>%
  
  # Fill missing classes
  complete(
    cancer_type,
    dosage_class = classes,
    fill = list(n_genes = 0, proportion = 0)
  ) %>%
  
  group_by(cancer_type) %>%
  mutate(total_genes = sum(n_genes)) %>%
  ungroup()

dosage_stats

median_class_prop <- dosage_stats %>%
  filter(
    !cancer_type %in% c("s1", "s2"),
    dosage_class %in% c("DSG", "DCG", "DIG", "HYPER", "Mixed", "UNC-amb")
  ) %>%
  group_by(dosage_class) %>%
  summarise(
    median_proportion = median(proportion, na.rm = TRUE),
    mean_proportion = mean(proportion, na.rm = TRUE),
    sd_proportion = sd(proportion, na.rm = TRUE),
    min_proportion = min(proportion, na.rm = TRUE),
    max_proportion = max(proportion, na.rm = TRUE),
    n_cancer_types = n_distinct(cancer_type),
    .groups = "drop"
  ) %>%
  arrange(desc(median_proportion))

median_class_prop

median_class_prop %>%
  mutate(
    median_percent = percent(median_proportion, accuracy = 0.1),
    mean_percent = percent(mean_proportion, accuracy = 0.1)
  )

### Wide-format

dosage_stats_wide <- dosage_stats %>%
  select(cancer_type, dosage_class, n_genes) %>%
  pivot_wider(
    names_from = dosage_class,
    values_from = n_genes,
    values_fill = 0
  )

dosage_stats_wide

ggplot(
  median_class_prop,
  aes(
    x = reorder(dosage_class, median_proportion),
    y = median_proportion,
    fill = dosage_class
  )
) +
  geom_col(width = 0.7) +
  scale_fill_manual(values = class_colors) +
  scale_y_continuous(labels = percent_format(accuracy = 1)) +
  coord_flip() +
  labs(
    title = "",
    x = NULL,
    y = "Median proportion"
  ) +
  theme_bw(base_size = 13)

### Stacked barplot per cancer type - Global class composition ###
# Most cancers exhibit a mixture of dosage-sensitive and compensated drivers

p_barplot <- function(
    dosage_stats,
    colors = class_colors,
    count_col = "n_genes",
    as_percent = TRUE
) {
  
  plot_df <- dosage_stats %>%
    filter(!cancer_type %in% c("s1", "s2")) %>%
    mutate(
      dosage_class = factor(dosage_class, levels = names(colors))
    )
  
  if (as_percent) {
    plot_df <- plot_df %>%
      group_by(cancer_type) %>%
      mutate(value = .data[[count_col]] / sum(.data[[count_col]])) %>%
      ungroup()
    y_lab <- "Proportion of genes (%)"
  } else {
    plot_df <- plot_df %>%
      mutate(value = .data[[count_col]])
    y_lab <- "Number of genes"
  }
  
  ggplot(plot_df, aes(
    x = fct_reorder(cancer_type, value, .fun = sum),
    y = value,
    fill = dosage_class
  )) +
    geom_col(width = 0.8, color = "white", linewidth = 0.2) +
    scale_fill_manual(values = colors, drop = FALSE) +
    labs(
      x = "Cancer type",
      y = y_lab,
      fill = "Dosage class"
    ) +
    theme_bw(base_size = 13) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      legend.position = "right"
    ) +
    {
      if (as_percent)
        scale_y_continuous(labels = percent_format(accuracy = 1))
      else
        scale_y_continuous()
    }
}

p1 <- p_barplot(dosage_stats)
p1

ggsave("plots/tcga/barplot_global.png", plot = p1, dpi = 400, width = 7, height = 5)

### Heatmap gene × cancer type - Driver classification ###
# Certain tumour types show stronger dosage coupling.

p_driver_heatmap <- function(
    dosage_stats,
    colors = class_colors,
    value_col = "proportion"
) {
 
  heat_df <- dosage_stats %>%
    filter(!cancer_type %in% c("s1", "s2")) %>%
    mutate(
      dosage_class = factor(dosage_class, levels = names(colors))
    )
  
  ggplot(
    heat_df,
    aes(
      x = dosage_class,
      y = cancer_type,
      fill = .data[[value_col]]
    )
  ) +
    geom_tile(color = "white", linewidth = 0.4) +
    
    # smoother 3-color gradient
    scale_fill_gradient2(
      low = "#f7f7f7",
      mid = "#d4e8e1",
      high = "#2e8c7a",
      midpoint = median(heat_df[[value_col]], na.rm = TRUE),
      name = value_col
    ) +
    
    labs(
      x = "Dosage class",
      y = "Cancer type",
      title = "",
      subtitle = ""
    ) +
    
    theme_bw(base_size = 13) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_text(face = "plain"),
      plot.title = element_text(face = "plain"),
      panel.grid = element_blank()
    )
}

p2 <- p_driver_heatmap(dosage_stats)
p2

ggsave("plots/tcga/heatmap_global.png", plot = p2, dpi = 400, width = 6, height = 5)


### ONC vs TSG comparison ###
# Oncogenes are frequently dosage-sensitive, whereas tumour suppressors exhibit more heterogeneous behaviour.

oncokb <- read_tsv("TCGA/oncokb_cancerGeneList.tsv")

oncokb_clean <- oncokb %>%
  transmute(
    gene = `Hugo Symbol`,
    gene_group = case_when(
      `Is Oncogene` == "Yes" &
        `Is Tumor Suppressor Gene` != "Yes" ~ "ONC",
      
      `Is Tumor Suppressor Gene` == "Yes" &
        `Is Oncogene` != "Yes" ~ "TSG",
      
      `Is Oncogene` == "Yes" &
        `Is Tumor Suppressor Gene` == "Yes" ~ "Dual-role",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(gene_group))

interp_dir <- "TCGA/results_interpretation"

interp_files <- file.path(interp_dir, c(
  "skcm_thca_interp.csv",
  "prad_hnsc_interp.csv",
  "luad_lusc_interp.csv",
  "kirc_lihc_interp.csv",
  "gbm_lgg_interp.csv",
  "coad_read_interp.csv",
  "brca_ov_interp.csv"
))

interp_data <- interp_files %>%
  set_names(basename(interp_files)) %>%
  map_dfr(
    ~ read_csv(.x, show_col_types = FALSE),
    .id = "source_file"
  ) %>%
  mutate(
    cancer_pair = source_file %>%
      str_remove("_interp\\.csv$") %>%
      toupper()
  )

classification_df <- interp_data %>%
  select(gene, summary_label) %>%
  separate_rows(summary_label, sep = "\\|") %>%
  mutate(summary_label = str_trim(summary_label)) %>%
  filter(str_detect(summary_label, ":")) %>%
  separate_rows(summary_label, sep = ",") %>%
  mutate(summary_label = str_trim(summary_label)) %>%
  extract(
    summary_label,
    into = c("cancer_type", "dosage_class"),
    regex = "^([^:]+):(.+)$"
  ) %>%
  mutate(
    cancer_type = str_trim(cancer_type),
    dosage_class = str_trim(dosage_class)
  ) %>%
  filter(
    dosage_class %in% classes,
    !cancer_type %in% c("s1", "s2")
  ) %>%
  distinct(gene, cancer_type, dosage_class)

dosage_annot <- dosage_stats %>%
  left_join(
    classification_df %>%
      distinct(gene, cancer_type, dosage_class),
    by = c("cancer_type", "dosage_class")
  ) %>%
  left_join(oncokb_clean, by = "gene") %>%
  filter(!is.na(gene_group))


gene_class_table <- classification_df %>%
  left_join(oncokb_clean, by = "gene") %>%
  filter(!is.na(gene_group))


onc_enrichment <- gene_class_table %>%
  filter(gene_group %in% c("ONC", "TSG")) %>%
  group_split(cancer_type) %>%
  map_dfr(function(dat) {
    
    dat <- dat %>%
      mutate(
        dosage_sensitive =
          dosage_class %in% c("DSG", "HYPER")
      )
    
    # ONC vs TSG for DSG/HYPER
    tab <- table(
      dat$gene_group,
      dat$dosage_sensitive
    )
    
    ft <- fisher.test(tab)
    
    tibble(
      cancer_type = unique(dat$cancer_type),
      odds_ratio = unname(ft$estimate),
      ci_low = ft$conf.int[1],
      ci_high = ft$conf.int[2],
      p_value = ft$p.value
    )
  }) %>%
  mutate(
    log2_or = log2(odds_ratio),
    ci_low_log2 = log2(ci_low),
    ci_high_log2 = log2(ci_high),
    significance = ifelse(
      p_value < 0.05,
      "p-value < 0.05",
      "n.s."
    )
  )


tsg_enrichment <- gene_class_table %>%
  filter(gene_group %in% c("ONC", "TSG")) %>%
  group_split(cancer_type) %>%
  map_dfr(function(dat) {
    
    dat <- dat %>%
      mutate(
        buffered =
          dosage_class %in% c("DCG", "Mixed")
      )
    
    # IMPORTANT:
    # TSG first, ONC second
    dat$gene_group <- factor(
      dat$gene_group,
      levels = c("TSG", "ONC")
    )
    
    tab <- table(
      dat$gene_group,
      dat$buffered
    )
    
    ft <- fisher.test(tab)
    
    tibble(
      cancer_type = unique(dat$cancer_type),
      odds_ratio = unname(ft$estimate),
      ci_low = ft$conf.int[1],
      ci_high = ft$conf.int[2],
      p_value = ft$p.value
    )
  }) %>%
  mutate(
    log2_or = log2(odds_ratio),
    ci_low_log2 = log2(ci_low),
    ci_high_log2 = log2(ci_high),
    significance = ifelse(
      p_value < 0.05,
      "p-value < 0.05",
      "n.s."
    )
  )

tsg_enrichment <- tsg_enrichment %>%
  mutate(
    log2_or = -log2_or,
    ci_low_log2 = -ci_low_log2,
    ci_high_log2 = -ci_high_log2
  )

onc_enrichment <- onc_enrichment %>%
  mutate(
    log2_or = -log2_or,
    ci_low_log2 = -ci_low_log2,
    ci_high_log2 = -ci_high_log2
  )

plot_forest <- function(df, title_text) {
  
  ggplot(
    df,
    aes(
      x = log2_or,
      y = reorder(cancer_type, log2_or),
      color = significance
    )
  ) +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "grey50",
      linewidth = 1
    ) +
    
    geom_errorbarh(
      aes(
        xmin = ci_low_log2,
        xmax = ci_high_log2
      ),
      height = 0.15,
      linewidth = 1.2
    ) +
    
    geom_point(size = 4) +
    
    scale_color_manual(values = c(
      "n.s." = "#1f77b4",
      "p-value < 0.05" = "#d95a6f"
    )) +
    
    labs(
      title = title_text,
      x = expression(log[2](" odds ratio")),
      y = NULL,
      color = NULL
    ) +
    
    theme_bw(base_size = 18) +
    
    theme(
      legend.position = "right",
      panel.grid.minor = element_blank()
    )
}

p3 <- plot_forest(
  onc_enrichment,
  "ONC enrichment for DSG/HYPER"
)
p3

p4 <- plot_forest(
  tsg_enrichment,
  "TSG enrichment for DCG/Mixed"
)

p4
### Dotplot - Recurrent driver summary ###
# Some drivers show conserved dosage behaviour across tissues.

# input table should contain at least:
# gene | cancer_type | dosage_class
# example classes: DSG, DCG, DIG, Mixed, HYPER, UNC-amb


p_driver_dosage <- function(data) {
  
  oncogenes <- c(
    "KRAS", "MDM4", "MTOR", "ERBB3", "CDK4", "FGFR3", "BRAF"
  )
  
  tsgs <- c(
    "CDKN2A", "FOXO1", "TP53", "GATA3", "APC", "RB1", "IRF1"
  )
  
  driver_order <- c(oncogenes, tsgs)
  
  class_colors <- c(
    "DSG" = "#90353B",
    "DCG" = "#e27e00",
    "HYPER" = "#00887D",
    "Mixed" = "#9467BD",
    "DIG" = "#C49C94",
    "UNC-amb" = "#cac27e"
  )
  
  dosage_results <- data %>%
    filter(gene %in% driver_order) %>%
    select(gene, starts_with("response_class_")) %>%
    pivot_longer(
      cols = starts_with("response_class_"),
      names_to = "cancer_type",
      values_to = "dosage_class"
    ) %>%
    mutate(
      cancer_type = str_remove(cancer_type, "response_class_"),
      gene_type = case_when(
        gene %in% oncogenes ~ "Oncogene",
        gene %in% tsgs ~ "Tumour suppressor",
        TRUE ~ NA_character_
      ),
      dosage_class = factor(
        dosage_class,
        levels = c("DSG", "DCG", "HYPER", "Mixed", "DIG", "UNC-amb")
      ),
      gene = factor(gene, levels = rev(driver_order))
    ) %>%
    filter(!is.na(dosage_class))
  
  gene_labels <- setNames(
    ifelse(
      driver_order %in% oncogenes,
      paste0("<span style='color:#D55E00; font-style:italic;'>", driver_order, "</span>"),
      paste0("<span style='color:#0072B2; font-style:italic;'>", driver_order, "</span>")
    ),
    driver_order
  )
  
  ggplot(
    dosage_results,
    aes(
      x = cancer_type,
      y = gene,
      fill = dosage_class
    )
  ) +
    geom_point(
      shape = 21,
      size = 6.5,
      color = "black",
      stroke = 0.35
    ) +
    scale_fill_manual(
      values = class_colors,
      drop = FALSE
    ) +
    scale_y_discrete(
      labels = gene_labels
    ) +
    labs(
      x = "Cancer type",
      y = "Driver gene",
      fill = "Dosage class",
      title = ""
    ) +
    theme_bw(base_size = 13) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        face = "plain"
      ),
      axis.text.y = ggtext::element_markdown(size = 12),
      axis.title = element_text(size = 14),
      plot.title = element_text(
        face = "bold",
        hjust = 0.5,
        size = 15
      ),
      legend.title = element_text(face = "plain"),
      panel.grid.major = element_line(
        color = "grey90",
        linewidth = 0.25
      ),
      panel.grid.minor = element_blank()
    )
}

p5 <- p_driver_dosage(data)
p5

ggsave("plots/tcga/dotplot_onc_tsg.png", plot = p5, dpi = 400, width = 7, height = 6)


# OncoKB canonical drivers
oncokb <- read_tsv("TCGA/oncokb_cancerGeneList.tsv", show_col_types = FALSE)

canonical_drivers <- oncokb %>%
  transmute(
    gene = `Hugo Symbol`,
    gene_group = case_when(
      `Is Oncogene` == "Yes" & `Is Tumor Suppressor Gene` != "Yes" ~ "ONC",
      `Is Tumor Suppressor Gene` == "Yes" & `Is Oncogene` != "Yes" ~ "TSG",
      `Is Oncogene` == "Yes" & `Is Tumor Suppressor Gene` == "Yes" ~ "Dual-role",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(gene_group)) %>%
  distinct(gene, gene_group)

# classification_df should contain:
# gene, cancer_type, dosage_class

driver_recurrence <- classification_df %>%
  filter(
    !cancer_type %in% c("s1", "s2"),
    gene %in% canonical_drivers$gene
  ) %>%
  left_join(canonical_drivers, by = "gene") %>%
  distinct(gene, gene_group, cancer_type, dosage_class) %>%
  group_by(gene, gene_group) %>%
  summarise(
    n_cancer_types = n_distinct(cancer_type),
    n_DSG = sum(dosage_class == "DSG", na.rm = TRUE),
    n_DCG = sum(dosage_class == "DCG", na.rm = TRUE),
    n_DIG = sum(dosage_class == "DIG", na.rm = TRUE),
    n_HYPER = sum(dosage_class == "HYPER", na.rm = TRUE),
    n_Mixed = sum(dosage_class == "Mixed", na.rm = TRUE),
    n_UNC_amb = sum(dosage_class == "UNC-amb", na.rm = TRUE),
    
    n_dosage_sensitive = sum(dosage_class %in% c("DSG", "HYPER"), na.rm = TRUE),
    n_context_heterogeneous = sum(dosage_class %in% c("DCG", "Mixed"), na.rm = TRUE),
    
    recurrence_score = n_dosage_sensitive / n_cancer_types,
    heterogeneity_score = n_context_heterogeneous / n_cancer_types,
    
    recurrent_class = names(sort(table(dosage_class), decreasing = TRUE))[1],
    .groups = "drop"
  ) %>%
  arrange(desc(recurrence_score), desc(n_dosage_sensitive))

driver_recurrence


driver_recurrence <- driver_recurrence %>%
  filter(gene_group %in% c("ONC", "TSG")) %>%
  mutate(
    gene_group = factor(gene_group, levels = c("ONC", "TSG")),
    
    propagation_fraction = n_dosage_sensitive / n_cancer_types,
    buffering_fraction = n_context_heterogeneous / n_cancer_types
  )

summary(driver_recurrence$propagation_fraction)
summary(driver_recurrence$buffering_fraction)
summary(driver_recurrence$heterogeneity_score)

# Statistical tests
wilcox_propagation <- wilcox.test(
  propagation_fraction ~ gene_group,
  data = driver_recurrence
)

wilcox_buffering <- wilcox.test(
  buffering_fraction ~ gene_group,
  data = driver_recurrence
)

wilcox_heterogeneity <- wilcox.test(
  heterogeneity_score ~ gene_group,
  data = driver_recurrence
)

wilcox_propagation
wilcox_buffering
wilcox_heterogeneity


# Shared theme
theme_driver <- theme_bw(base_size = 13) +
  theme(
    axis.text = element_text(color = "black"),
    axis.title = element_text(size = 10),
    plot.title = element_text(face = "plain", hjust = 0.5),
    legend.position = "none"
  )

gene_group_colors <- c(
  "ONC" = "#D55E00",
  "TSG" = "#0072B2"
)

# 1. Propagation recurrence: DSG/HYPER
p_prop <- ggplot(
  driver_recurrence,
  aes(
    x = gene_group,
    y = propagation_fraction,
    fill = gene_group
  )
) +
  geom_violin(
    width = 0.8,
    alpha = 0.35,
    color = NA,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  #geom_jitter(
    #aes(color = gene_group),
    #width = 0.08,
    #size = 2.2,
    #alpha = 0.75
  #) +
  scale_fill_manual(values = gene_group_colors) +
  scale_color_manual(values = gene_group_colors) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  labs(
    title = "DSG/HYPER recurrence",
    x = NULL,
    y = "Fraction DSG/HYPER"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    label.y.npc = 0.92
  ) +
  theme_driver

# 2. Buffering / context-heterogeneous recurrence: DCG/Mixed
p_buff <- ggplot(
  driver_recurrence,
  aes(
    x = gene_group,
    y = buffering_fraction,
    fill = gene_group
  )
) +
  geom_violin(
    width = 0.8,
    alpha = 0.35,
    color = NA,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  #geom_jitter(
    #aes(color = gene_group),
    #width = 0.08,
    #size = 2.2,
    #alpha = 0.75
  #) +
  scale_fill_manual(values = gene_group_colors) +
  scale_color_manual(values = gene_group_colors) +
  scale_y_continuous(
    labels = scales::percent_format(accuracy = 1),
    limits = c(0, 1)
  ) +
  labs(
    title = "DCG/Mixed recurrence",
    x = NULL,
    y = "Fraction DCG/Mixed"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    label.y.npc = 0.92
  ) +
  theme_driver

# 3. Heterogeneity score
p_hetero <- ggplot(
  driver_recurrence,
  aes(
    x = gene_group,
    y = heterogeneity_score,
    fill = gene_group
  )
) +
  geom_violin(
    width = 0.8,
    alpha = 0.35,
    color = NA,
    trim = FALSE
  ) +
  geom_boxplot(
    width = 0.18,
    outlier.shape = NA,
    alpha = 0.75
  ) +
  #geom_jitter(
    #aes(color = gene_group),
    #width = 0.08,
    #size = 2.2,
    #alpha = 0.75
  #) +
  scale_fill_manual(values = gene_group_colors) +
  scale_color_manual(values = gene_group_colors) +
  labs(
    title = "Heterogeneity",
    x = NULL,
    y = "Normalized entropy"
  ) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format",
    label.y.npc = 0.92
  ) +
  theme_driver

# Combined figure
recurrence_summary_plot <- p_prop | p_buff | p_hetero

p6 <- recurrence_summary_plot +
  plot_annotation(
    title = "",
    theme = theme(
      plot.title = element_text(
        face = "plain",
        size = 16,
        hjust = 0.5
      )
    )
  )

p6

ggsave("plots/tcga/driver_recurrence_heter.pdf",
  recurrence_summary_plot,
  width = 12,
  height = 4,
  dpi = 400
)


### CN burden association - for each cancer type 'average CN burden' vs 'fraction DSG/HYPER' ###
# Sperman correlation

long_dir <- "TCGA/test_drivers"

long_files <- file.path(long_dir, c(
  "skcm_thca_long.csv",
  "prad_hnsc_long.csv",
  "luad_lusc_long.csv",
  "kirc_lihc_long.csv",
  "gbm_lgg_long.csv",
  "coad_read_long.csv",
  "brca_ov_long.csv"
))

file.exists(long_files)

class_colors <- c(
  "DSG" = "#90353B",
  "DCG" = "#e27e00",
  "HYPER" = "#00887D",
  "Mixed" = "#9467BD",
  "DIG" = "#C49C94",
  "UNC-lowCN" = "#C7C7C7",
  "UNC-amb" = "#cac27e"
)


long_data <- map_dfr(
  long_files,
  function(f) {
    
    message("Reading: ", basename(f))
    
    df <- read_csv(f, show_col_types = FALSE)
    
    df$source_file <- basename(f)
    
    df
  }
)

long_data %>% count(source_file)
long_data %>% count(subtype, sort = TRUE)

long_data <- long_data %>%
  rename(cancer_type = subtype) %>% 
  mutate(expression_log2 = log2(expr + 1)
  )

plot_data <- long_data %>%
  left_join(classification_df, by = c("gene", "cancer_type"))


plot_cn_burden <- function(
    long_data,
    dosage_stats,
    cn_col = "copies",
    cancer_col = "cancer_type",
    class_col = "dosage_class",
    count_col = "n_genes"
) {
  
  burden_df <- long_data %>%
    mutate(cn_value = as.numeric(.data[[cn_col]])) %>%
    filter(
      !is.na(cn_value),
      !.data[[cancer_col]] %in% c("s1", "s2")) %>%
    group_by(cancer_type = .data[[cancer_col]]) %>%
    summarise(
      avg_cn_burden = mean(abs(cn_value - 2), na.rm = TRUE),
      .groups = "drop"
    )
  
  frac_df <- dosage_stats %>%
    filter(
      !cancer_type %in% c("s1", "s2")
    ) %>%
    group_by(cancer_type) %>%
    summarise(
      total_genes = sum(.data[[count_col]], na.rm = TRUE),
      dsg_hyper_genes = sum(
        .data[[count_col]][.data[[class_col]] %in% c("Mixed")],
        na.rm = TRUE
      ),
      frac_DSG_HYPER = dsg_hyper_genes / total_genes,
      .groups = "drop"
    )
  
  plot_df <- burden_df %>%
    inner_join(frac_df, by = "cancer_type")
  
  cor_res <- cor.test(
    plot_df$avg_cn_burden,
    plot_df$frac_DSG_HYPER,
    method = "spearman",
    exact = FALSE
  )
  
  rho <- unname(cor_res$estimate)
  pval <- cor_res$p.value
  
  ggplot(plot_df, aes(x = avg_cn_burden, y = frac_DSG_HYPER)) +
    geom_point(size = 3, alpha = 0.85, color = "darkred") +
    geom_smooth(
      method = "lm",
      se = TRUE,
      linewidth = 1,
      color = "darkblue"
    ) +
    geom_text_repel(
      aes(label = cancer_type),
      size = 4,
      max.overlaps = Inf
    ) +
    scale_y_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      title = "",
      subtitle = paste0(
        "Spearman rho = ", round(rho, 2),
        ", p = ", signif(pval, 3)
      ),
      x = "Average CN burden",
      y = "Fraction Mixed genes"
    ) +
    theme_bw(base_size = 14)
}

p7 <- plot_cn_burden(
  long_data = plot_data,
  dosage_stats = dosage_stats,
  cn_col = "copies"
)
p7

p8 <- plot_cn_burden(
  long_data = plot_data,
  dosage_stats = dosage_stats,
  cn_col = "copies"
)
p8

p9 <- plot_cn_burden(
  long_data = plot_data,
  dosage_stats = dosage_stats,
  cn_col = "copies"
)
p9

ggsave("plots/tcga/cn_burden_dcg.png", plot = p8, dpi = 400, width = 6, height = 6)


# Fifures

fig1 <- (p1 | p2) +
  plot_annotation(tag_levels = "A")
fig1

fig2 <- (p6 | p4 | p5) +
  plot_annotation(tag_levels = "A")
fig2

fig3 <- (p7 | p8 | p9) +
  plot_annotation(tag_levels = "A")
fig3


ggsave("plots/tcga/pan_cancer_summary.pdf", plot = fig1, dpi = 400, width = 12, height = 6)
ggsave("plots/tcga/canonical_drivers.pdf", plot = fig2, dpi = 400, width = 14, height = 6)
ggsave("plots/tcga/cn_burden.pdf", plot = fig3, dpi = 400, width = 14, height = 5)


# Clean individual plots
p5_clean <- p5 +
  theme(
    legend.position = "right",
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = ggtext::element_markdown(size = 10),
    plot.margin = margin(5, 10, 5, 5)
  )
p5_clean

p3_clean <- p3 +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    legend.key.width = unit(1.0, "cm"),
    plot.title = element_text(size = 15),
    axis.title = element_text(size = 15)
  )
p3_clean

p4_clean <- p4 +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_blank(),
    legend.text = element_text(size = 14),
    legend.key.width = unit(1.0, "cm"),
    plot.title = element_text(size = 15),
    axis.title = element_text(size = 15)
  )

p4_clean

p_prop_clean <- p_prop +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 15),
    axis.title.y = element_text(size = 9),
    axis.text = element_text(size = 9)
  )

p_buff_clean <- p_buff +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 15),
    axis.title.y = element_text(size = 9),
    axis.text = element_text(size = 9)
  )

p_hetero_clean <- p_hetero +
  theme(
    legend.position = "none",
    plot.title = element_text(size = 15),
    axis.title.y = element_text(size = 9),
    axis.text = element_text(size = 9)
  )

# Better layout:
# A
# B C
# D E F

combined_plot <- 
  p5_clean /
  (p_prop_clean | p_buff_clean | p_hetero_clean) /
  (p3_clean | p4_clean)+
  plot_layout(
    heights = c(1.20, 1.0, 1.5)
  ) +
  plot_annotation(
    tag_levels = "A",
    theme = theme(
      plot.tag = element_text(
        face = "plain",
        size = 16
      ),
      plot.tag.position = c(0, 1)
    )
  ) &
  theme(
    #legend.position = "bottom",
    plot.tag = element_text(face = "plain", size = 16),
    plot.tag.position = c(0, 1)
  )
combined_plot

ggsave(
  "plots/tcga/canonical_driver_dosage_combined.pdf",
  combined_plot,
  width = 12,
  height = 12,
  dpi = 400
)

### Example gene scatterplots ###
# For a few iconic drivers show:
# - copy number vs expression scatter
# - posterior fit
# - classification

#long_files <- list.files(long_dir, pattern = "_long\\.csv$", full.names = TRUE)
#interp_files <- list.files(interp_dir, pattern = "_interp\\.csv$", full.names = TRUE)


iconic_drivers <- c(
  "MYC", "ERBB3", "CDK4", "BRAF",
  "TP53", "RB1", "GATA3", "APC"
)


plot_gene_dosage_scatter <- function(
    plot_data,
    gene_name,
    cancer,
    cn_col = "copies",
    expr_col = "expression_log2",
    class_col = "dosage_class",
    fit_method = c("lm", "loess"),
    colors = class_colors
) {
  fit_method <- match.arg(fit_method)
  
  df <- plot_data %>%
    filter(
      gene == gene_name,
      cancer_type == cancer
    ) %>%
    filter(
      !is.na(.data[[cn_col]]),
      !is.na(.data[[expr_col]])
    )
  
  if (nrow(df) == 0) {
    warning(glue("No data found for {gene_name} in {cancer}"))
    return(NULL)
  }
  
  gene_class <- df %>%
    pull(.data[[class_col]]) %>%
    unique() %>%
    na.omit()
  
  gene_class <- ifelse(length(gene_class) == 0, "unclassified", gene_class[1])
  
  ggplot(df, aes(x = .data[[cn_col]], y = .data[[expr_col]])) +
    geom_point(
      alpha = 0.45,
      size = 1.5,
      color = "grey35"
    ) +
    geom_smooth(
      method = fit_method,
      se = TRUE,
      linewidth = 1.1,
      color = ifelse(gene_class %in% names(colors), colors[[gene_class]], "black")
    ) +
    labs(
      title = glue("{gene_name} in {cancer}"),
      subtitle = glue("{gene_class}"),
      x = "Copy number",
      y = "Expression (log)"
    ) +
    theme_classic(base_size = 13) +
    theme(
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(color = ifelse(
        gene_class %in% names(colors),
        colors[[gene_class]],
        "black"
      ))
    )
}

plot_iconic_drivers <- function(
    plot_data,
    genes = iconic_drivers,
    cancers = NULL,
    cn_col = "copies",
    expr_col = "expression_log2",
    fit_method = "lm",
    ncol = 3
) {
  if (is.null(cancers)) {
    cancers <- sort(unique(plot_data$cancer_type))
  }
  
  combos <- expand.grid(
    gene_name = genes,
    cancer = cancers,
    stringsAsFactors = FALSE
  )
  
  plots <- pmap(
    combos,
    function(gene_name, cancer) {
      plot_gene_dosage_scatter(
        plot_data = plot_data,
        gene_name = gene_name,
        cancer = cancer,
        cn_col = cn_col,
        expr_col = expr_col,
        fit_method = fit_method
      )
    }
  )
  
  plots <- compact(plots)
  
  wrap_plots(plots, ncol = ncol)
}

p9 <- plot_gene_dosage_scatter(
  plot_data,
  gene_name = "CDK4",
  cancer = "LUAD",
  fit_method = "lm"
)

p9

ggsave("plots/tcga/genes_examples.png", plot = p7, dpi = 400, width = 6, height = 6)


p10 <- plot_iconic_drivers(
  plot_data,
  genes = c("ERBB2", "CDK4", "TP53"),
  cancers = c("BRCA", "OV", "LUAD", "LUSC"),
  fit_method = "lm",
  ncol = 4
)

p10

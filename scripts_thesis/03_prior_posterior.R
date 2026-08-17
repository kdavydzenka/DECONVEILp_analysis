setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse", "ggtext", "ggnewscale", "ggtext")
sapply(pkgs, require, character.only = TRUE)

### Load data ###

res_crc <- read.csv("results/crc/crc_res_mcmc_drivers.csv") 

res_crc <- res_crc %>%
  dplyr::filter(fit_flag == "ok")   

### Select reppresentative genes ###

strong_scaling <- res_crc %>%
  filter(
    abs(lp_dev_2to4_s1_median) < 0.10,
    lp_scaling_2to4_s1_median > 0.15
  ) %>%
  arrange(desc(lp_scaling_2to4_s1_median)) %>%
  slice(1)

strong_dev <- res_crc %>%
  filter(
    abs(lp_scaling_2to4_s1_median) < 0.10,
    abs(lp_dev_2to4_s1_median) > 0.15
  ) %>%
  arrange(desc(abs(lp_dev_2to4_s1_median))) %>%
  slice(1)

mixed_gene <- res_crc %>%
  filter(
    abs(lp_scaling_2to4_s1_median) > 0.15,
    abs(lp_dev_2to4_s1_median) > 0.15
  ) %>%
  arrange(desc(abs(lp_scaling_2to4_s1_median) + abs(lp_dev_2to4_s1_median))) %>%
  slice(1)

null_gene <- res_crc %>%
  filter(
    abs(lp_scaling_2to4_s1_median) < 0.10,
    abs(lp_dev_2to4_s1_median) < 0.10
  ) %>%
  slice(1)

baseline_only <- res_crc %>%
  filter(
    lfsr_tumor < 0.05,
    abs(tumor0_lfc_median) > 0.5,
    
    abs(lp_2to4_s1_median) < 0.10,
    abs(lp_2to4_s2_median) < 0.10,
    abs(lp_2to3_s1_median) < 0.10,
    abs(lp_2to3_s2_median) < 0.10,
    abs(lp_2to1_s1_median) < 0.10,
    abs(lp_2to1_s2_median) < 0.10
  ) %>%
  arrange(desc(abs(tumor0_lfc_median))) %>%
  slice(1)

rep_genes <- unique(c(
  strong_scaling$gene,
  strong_dev$gene,
  mixed_gene$gene,
  null_gene$gene,
  baseline_only$gene
))
rep_genes


### Define empirical prior distributions ###

b1_mu <- 0.40
b1_sd <- 0.50

b2_mu <- 0.0
b2_sd <- 0.3

b0_mu <- 5.00
b0_sd <- 2.00

# Generate prior vs posterior density plot

#post <- read.csv("results/crc/genes_posterior_draws.csv")

post <- read.csv("results/crc/genes_posterior_draws_v2.csv")

post <- post %>%
  mutate(
    param_group = case_when(
      param == "b0" ~ "b0",
      param == "b_scaling" ~ "b1",
      param == "b_deviation" ~ "b2",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(param_group)) %>%
  filter(!is.na(subtype))

priors <- tribble(
  ~param_group, ~mu,      ~sd,
  "b0",         5.00,    2.0,
  "b1",         0.40,  0.50,
  "b2",         0.0,  0.3
)

#Build a prior density grid (same prior, repeated for all genes)

# range for x per param_group (expanded to cover prior support)
prior_grid <- post %>%
  group_by(param_group) %>%
  summarise(
    min_val = min(value),
    max_val = max(value),
    .groups = "drop"
  ) %>%
  inner_join(priors, by = "param_group") %>%
  mutate(
    x_min = pmin(min_val, mu - 3 * sd),
    x_max = pmax(max_val, mu + 3 * sd)
  ) %>%
  group_by(param_group, mu, sd) %>%
  do({
    xs <- seq(.$x_min[1], .$x_max[1], length.out = 400)
    tibble(x = xs, density = dnorm(xs, mean = .$mu[1], sd = .$sd[1]))
  }) %>%
  ungroup()

param_labels <- c(
  "b0" = "b0 (baseline)",
  "b1" = "b1 (scaling)",
  "b2" = "b2 (deviation)"
)


plot_prior_posterior_hist <- function(
    post_file,
    genes_keep = NULL,
    subtype_keep = NULL,
    out_file = NULL,
    width = 8,
    height = 10,
    dpi = 400,
    bins = 40
) {

  # Load posterior draws
  post <- read_csv(post_file, show_col_types = FALSE)
  
  # Keep only beta parameters and map to plotting labels
  post <- post %>%
    mutate(
      param_group = case_when(
        param == "b0" ~ "b0",
        param == "b_scaling" ~ "b1",
        param == "b_deviation" ~ "b2",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(param_group))
  
  # Optional gene filtering
  if (!is.null(genes_keep)) {
    post <- post %>% filter(gene %in% genes_keep)
  }
  
  # Optional subtype filtering
  if (!is.null(subtype_keep)) {
    post <- post %>% filter(subtype %in% subtype_keep)
  }
  
  # Drop rows with missing subtype for these subtype-specific parameters
  post <- post %>% filter(!is.na(subtype))
  
  # Prior definitions
  
  priors <- tribble(
    ~param_group, ~mu,   ~sd,
    "b0",         5.00,  2.00,
    "b1",         0.40,  0.50,
    "b2",         0.00,  0.3
  )
  
  # Build prior density grid over a sensible x-range per parameter group
  prior_grid <- post %>%
    group_by(param_group) %>%
    summarise(
      min_val = min(value, na.rm = TRUE),
      max_val = max(value, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    inner_join(priors, by = "param_group") %>%
    mutate(
      x_min = pmin(min_val, mu - 3 * sd),
      x_max = pmax(max_val, mu + 3 * sd)
    ) %>%
    rowwise() %>%
    do({
      tibble(
        param_group = .$param_group,
        x = seq(.$x_min, .$x_max, length.out = 400),
        density = dnorm(seq(.$x_min, .$x_max, length.out = 400), mean = .$mu, sd = .$sd)
      )
    }) %>%
    ungroup()
  
  # 3. Labels
  param_labels <- c(
    "b0" = "b0 (baseline)",
    "b1" = "b1 (scaling)",
    "b2" = "b2 (deviation)"
  )
  
  # Optional custom gene labels
  #gene_labels <- c(
    #ASXL1    = "<span style='color:black;'>ASXL1 - Strong Scaling</span>",
    #ERBB2  = "<span style='color:black;'>ERBB2 - Strong Deviation</span>",
    #SMAD4  = "<span style='color:black;'>SMAD4 - Mixed</span>",
    #BCOR = "<span style='color:black;'>BCOR - Null</span>",
    #JUN = "<span style='color:black;'>JUN - Baseline</span>"
  #)
  
  gene_labels <- c(
    ASXL1    = "<span style='color:black;'>ASXL1 - Scaling</span>",
    ERBB2  = "<span style='color:black;'>ERBB2 - Deviation</span>",
    SMAD4  = "<span style='color:black;'>SMAD4 - Mixed</span>",
    BCOR = "<span style='color:black;'>BCOR - Null</span>",
    JUN = "<span style='color:black;'>JUN - Baseline</span>"
  )
  
  
  # keep only labels that exist in data
  gene_levels <- unique(post$gene)
  gene_labels <- gene_labels[names(gene_labels) %in% gene_levels]
  
  # Plot
  p <- ggplot() +
    # Posterior histograms by subtype
    geom_histogram(
      data = post,
      aes(x = value, y = after_stat(density), fill = subtype, colour = subtype),
      bins = bins,
      alpha = 0.25,
      position = "identity",
      linewidth = 0.3
    ) +
    # Prior curve
    geom_line(
      data = prior_grid,
      aes(x = x, y = density, linetype = "Prior"),
      colour = "black",
      linewidth = 0.8
    ) +
    facet_grid(
      rows = vars(gene),
      cols = vars(param_group),
      scales = "free_x",
      labeller = labeller(
        gene = if (length(gene_labels) > 0) gene_labels else label_value,
        param_group = param_labels
      )
    ) +
    scale_fill_manual(
      name = "Subtype",
      values = c("MSI" = "#E64B35B2", "MSS" = "#00468BB2")
    ) +
    scale_colour_manual(
      name = "Subtype",
      values = c("MSI" = "#E64B35B2", "MSS" = "#00468BB2")
    ) +
    scale_linetype_manual(
      name = "",
      values = c("Prior" = "dashed")
    ) +
    labs(
      x = "Parameter value",
      y = "Density",
      title = ""
    ) +
    theme_bw() +
    theme(
      strip.background = element_rect(fill = "grey85"),
      strip.text.x = element_text(size = 11),
      strip.text.y = ggtext::element_markdown(size = 11),
      legend.position = "right",
      legend.box = "horizontal",
      plot.title = element_text(hjust = 0.5),
      panel.spacing = unit(0.8, "lines")
    )
  
  if (!is.null(out_file)) {
    ggsave(out_file, plot = p, dpi = dpi, width = width, height = height)
  }
  
  return(p)
}

rep_genes <- c("ASXL1", "ERBB2", "SMAD4", "BCOR", "JUN")

p <- plot_prior_posterior_hist(
  post_file = "results/crc/genes_posterior_draws_v2.csv",
  genes_keep = rep_genes,
  out_file = "plots/density_prior_vs_post_v2.png",
  width = 8,
  height = 8.5
)

p

ggsave("plots/density_prior_vs_post_v2.png",
       plot = p, dpi = 400, width = 5, height = 7)

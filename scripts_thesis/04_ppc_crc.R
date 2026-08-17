setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse", "patchwork", "reticulate", "fs", "jsonlite", "ggtext")
sapply(pkgs, require, character.only = TRUE)
py_config()

### Load data ###

np <- import("numpy")
root <- "/Users/katsiarynadavydzenka/Documents/PhD_AI/bdgdm_stan/results/crc/fits_nb_de"
gene_dirs <- dir_ls(root, type = "directory")

ppc_df <- purrr::map_dfr(gene_dirs, function(gene_dir) {
  
  ppc_file <- file.path(gene_dir, "ppc_y_rep_thin.npz")
  
  if (!file.exists(ppc_file)) {
    return(NULL)
  }
  
  # load npz
  ppc <- np$load(ppc_file, allow_pickle = TRUE)
  
  y_rep <- py_to_r(ppc$f[["y_rep"]])
  y_obs <- py_to_r(ppc$f[["y_obs"]])
  
  # exact Python-style variance (ddof = 0)
  obs_mean <- mean(y_obs)
  obs_var <- mean((y_obs - obs_mean)^2)
  
  rep_means <- apply(y_rep, 1, mean)
  
  rep_vars <- apply(y_rep, 1, function(x) {
    mean((x - mean(x))^2)
  })
  
  tibble(
    gene = basename(gene_dir),
    ppc_p_mean = mean(rep_means >= obs_mean),
    ppc_p_var  = mean(rep_vars >= obs_var)
  )
})

head(ppc_df)

load_ppc_gene_stats <- function(gene_dir) {
  ppc_file <- file.path(gene_dir, "ppc_y_rep_thin.npz")
  
  ppc <- np$load(ppc_file, allow_pickle = TRUE)
  
  y_obs <- as.numeric(py_to_r(ppc$f[["y_obs"]]))
  y_rep <- py_to_r(ppc$f[["y_rep"]])
  
  obs_mean <- mean(y_obs)
  obs_var  <- var(y_obs)  # R var uses ddof = 1, same as np.var(..., ddof=1)
  
  rep_means <- apply(y_rep, 1, mean)
  rep_vars  <- apply(y_rep, 1, var)
  
  tibble(
    gene = basename(gene_dir),
    obs_mean = obs_mean,
    obs_var = obs_var,
    ppc_mean_med = median(rep_means),
    ppc_var_med = median(rep_vars),
    ppc_mean_q05 = quantile(rep_means, 0.05, names = FALSE),
    ppc_mean_q95 = quantile(rep_means, 0.95, names = FALSE),
    ppc_var_q05 = quantile(rep_vars, 0.05, names = FALSE),
    ppc_var_q95 = quantile(rep_vars, 0.95, names = FALSE)
  )
}

build_ppc_mv_table <- function(fit_root) {
  gene_dirs <- dir_ls(fit_root, type = "directory")
  
  map_dfr(gene_dirs, function(gene_dir) {
    ppc_file <- file.path(gene_dir, "ppc_y_rep_thin.npz")
    
    if (!file.exists(ppc_file)) {
      return(NULL)
    }
    
    load_ppc_gene_stats(gene_dir)
  })
}

FIT_ROOT <- "/Users/katsiarynadavydzenka/Documents/PhD_AI/bdgdm_stan/results/crc/fits_nb_de"
mv_df <- build_ppc_mv_table(FIT_ROOT)

dim(mv_df)
head(mv_df)

### Plot global ppc ###

#plot_global_ppc <- function(ppc_df, bins = 30) {
#  
#  expected <- nrow(ppc_df) / bins
#  
#  p_mean <- ggplot(ppc_df, aes(ppc_p_mean)) +
#    geom_histogram(
#      bins = bins,
#      color = "black",
#      fill = "steelblue",
#      alpha = 0.7
#    ) +
#    geom_hline(
#      yintercept = expected,
#      linetype = "dashed"
#    ) +
#    labs(
#      title = "Mean",
#      x = "Posterior predictive p-value",
#      y = "Frequency"
#    ) +
#    theme_bw(base_size = 11)
#  
#  p_var <- ggplot(ppc_df, aes(ppc_p_var)) +
#    geom_histogram(
#      bins = bins,
#      color = "black",
#      fill = "steelblue",
#      alpha = 0.7
#    ) +
#    geom_hline(
#      yintercept = expected,
#      linetype = "dashed"
#    ) +
#    labs(
#      title = "Variance",
#      x = "Posterior predictive p-value",
#      y = NULL
#    ) +
#    theme_bw(base_size = 11)
#  
#  p_mean + p_var +
#    plot_annotation(
#      title = "Posterior predictive check diagnostics"
#    )
#}

#p_global_ppc <- plot_global_ppc(ppc_df)
#p_global_ppc


### Mean-dispersion relationship ###

#p_mean_vs_dispersion <- function(mv_df) {
  
#  plot_df <- bind_rows(
#    tibble(
#      mean = mv_df$obs_mean,
#      disp = mv_df$obs_var /
#        pmax(mv_df$obs_mean, 1e-12),
#      source = "Observed"
#    ),
#    tibble(
#      mean = mv_df$ppc_mean_med,
#      disp = mv_df$ppc_var_med /
#        pmax(mv_df$ppc_mean_med, 1e-12),
#      source = "Posterior predictive"
#    )
#  )
#  
#  ggplot(plot_df, aes(mean, disp, color = source)) +
#    geom_point(alpha = 0.5, size = 2.8) +
#    scale_x_log10() +
#    scale_y_log10() +
#    scale_color_manual(
#      values = c(
#        "Observed" = "#D95F5F",               
#        "Posterior predictive" = "#4DB6C6"   
#      )
#    ) +
#    labs(
#      title = "Posterior predictive dispersion calibration",
#     x = "Mean expression (log10)",
#      y = "Dispersion (log10)",
#      color = NULL
#    ) +
#    theme_bw(base_size = 12) +
#    theme(plot.title = element_text(face = "plain", size = 15),
#      legend.position = "right",
#      #legend.direction = "horizontal",
#      legend.text = element_text(size = 12),
#      panel.grid.minor = element_blank(),
#      panel.grid.major = element_line(
#        colour = "grey88",
#        linewidth = 0.3),
#      axis.title = element_text(size = 12),
#      axis.text = element_text(size = 12)
#    )
#}

#disp_plot <- p_mean_vs_dispersion(mv_df)
#disp_plot

p_ppc_calibration <- function(mv_df) {
  
  plot_df <- tibble(
    gene = mv_df$gene,
    
    obs_mean = mv_df$obs_mean,
    pred_mean = mv_df$ppc_mean_med,
    
    obs_disp = mv_df$obs_var /
      pmax(mv_df$obs_mean, 1e-12),
    
    pred_disp = mv_df$ppc_var_med /
      pmax(mv_df$ppc_mean_med, 1e-12)
  )
  
  p_mean <- ggplot(plot_df, aes(obs_mean, pred_mean)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.8, color = "black") +
    geom_point(color = "#7dbfc2", alpha = 0.65, size = 2.6) +
    scale_x_log10() +
    scale_y_log10() +
    labs(
      title = "Mean calibration",
      x = "Observed mean expression (log)",
      y = "Posterior predictive mean (log)"
    ) +
    coord_equal() +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(
        colour = "grey79",
        linewidth = 0.3
      ),
      plot.title = element_text(size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 12)
    )
  
  p_disp <- ggplot(plot_df, aes(obs_disp, pred_disp)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.8, color = "grey40") +
    geom_point(color = "#daa18f", alpha = 0.65, size = 2.6) +
    scale_x_log10() +
    scale_y_log10() +
    labs(
      title = "Dispersion calibration",
      x = "Observed dispersion (log)",
      y = "Posterior predictive dispersion (log)"
    ) +
    coord_equal() +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(
        colour = "grey79",
        linewidth = 0.3
      ),
      plot.title = element_text(size = 14),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 12)
    )
  
  p_mean + p_disp +
    patchwork::plot_annotation(
      tag_levels = "A"
      #title = "Posterior predictive calibration",
    )
}

calibration_plot <- p_ppc_calibration(mv_df)
calibration_plot

ggsave("plots/global_ppc_scatter.pdf", calibration_plot, width = 8, height = 5)

### PPC representative genes ###

jsonlite <- jsonlite::fromJSON

DATA_PATH <- "/Users/katsiarynadavydzenka/Documents/PhD_AI/bdgdm_stan/CRC/data/stan_model_test"
FIT_ROOT <- "/Users/katsiarynadavydzenka/Documents/PhD_AI/bdgdm_stan/results/crc/fits_nb_de"
OUT_DIR  <- "/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis/plots"

df_long <- read_csv(file.path(DATA_PATH, "crc_joint_long_de_drivers.csv"))

rep_genes <- c("ASXL1", "ERBB2", "SMAD4", "BCOR", "JUN")

cn_bin <- function(x) {
  x <- round(as.numeric(x))
  pmin(pmax(x, 1), 4)
}


load_gene_ppc <- function(gene) {
  gene_dir <- file.path(FIT_ROOT, gene)
  ppc_file <- file.path(gene_dir, "ppc_y_rep_thin.npz")
  result_file <- file.path(gene_dir, "result.json")
  
  if (!file.exists(ppc_file)) {
    stop("Missing PPC file for gene: ", gene)
  }
  
  ppc <- np$load(ppc_file, allow_pickle = TRUE)
  
  result <- fromJSON(result_file)
  subtype_levels <- result$subtype_levels
  
  list(
    y_obs = as.numeric(py_to_r(ppc$f[["y_obs"]])),
    y_rep = py_to_r(ppc$f[["y_rep"]]),
    subtype_levels = subtype_levels
  )
}

prepare_gene_df <- function(gene, subtype_col = "subtype") {
  df <- df_long %>%
    filter(gene == !!gene) %>%
    drop_na(expr, copies, purity, sf, all_of(subtype_col)) %>%
    filter(
      expr >= 0,
      sf > 0,
      purity >= 0,
      purity <= 1
    ) %>%
    mutate(
      cn_bin = cn_bin(copies),
      cn_label = factor(
        paste0("CN=", if_else(cn_bin == 4, "4+", as.character(cn_bin))),
        levels = c("CN=1", "CN=2", "CN=3", "CN=4+")
      ),
      purity_label = purity_bin(purity)
    )
  
  df
}

summarise_ppc_by_group <- function(gene, group_col, n_draws_plot = 200) {
  ppc <- load_gene_ppc(gene)
  df <- prepare_gene_df(gene)
  
  if (nrow(df) != length(ppc$y_obs)) {
    stop(
      "Row mismatch for ", gene,
      ": df=", nrow(df),
      " vs y_obs=", length(ppc$y_obs)
    )
  }
  
  y_obs <- log1p(ppc$y_obs)
  y_rep <- log1p(ppc$y_rep)
  
  draws <- seq(1, nrow(y_rep), length.out = min(n_draws_plot, nrow(y_rep))) %>%
    round() %>%
    unique()
  
  y_rep <- y_rep[draws, , drop = FALSE]
  
  df <- df %>%
    mutate(row_id = row_number())
  
  groups <- df %>%
    distinct(subtype, !!sym(group_col)) %>%
    rename(group = !!sym(group_col)) %>%
    arrange(subtype, group)
  
  map_dfr(seq_len(nrow(groups)), function(i) {
    st <- groups$subtype[i]
    gr <- groups$group[i]
    
    idx <- df %>%
      filter(subtype == st, .data[[group_col]] == gr) %>%
      pull(row_id)
    
    if (length(idx) == 0) {
      return(NULL)
    }
    
    rep_means <- apply(y_rep[, idx, drop = FALSE], 1, mean)
    
    tibble(
      gene = gene,
      subtype = st,
      group = gr,
      observed = mean(y_obs[idx]),
      ppc_median = median(rep_means),
      ppc_lo = quantile(rep_means, 0.05, names = FALSE),
      ppc_hi = quantile(rep_means, 0.95, names = FALSE),
      n_samples = length(idx)
    )
  })
}

build_cn_ppc_df <- function(genes) {
  map_dfr(genes, summarise_ppc_by_group, group_col = "cn_label") %>%
    mutate(
      gene = factor(gene, levels = genes),
      group = factor(group, levels = c("CN=1", "CN=2", "CN=3", "CN=4+"))
    )
}


p_representative_ppc <- function(ppc_df,
                                 title,
                                 xlab = NULL) {
  
  gene_labels <- c(
    ASXL1 = "<span style='color:black;'>ASXL1 — Scaling</span>",
    ERBB2 = "<span style='color:black;'>ERBB2 — Deviation</span>",
    SMAD4 = "<span style='color:black;'>SMAD4 — Mixed</span>",
    BCOR  = "<span style='color:black;'>BCOR — Null</span>",
    JUN   = "<span style='color:black;'>JUN — Baseline</span>"
  )
  
  ggplot(ppc_df, aes(x = group)) +
    geom_ribbon(
      aes(ymin = ppc_lo,
          ymax = ppc_hi,
          group = 1,
          fill = "Posterior predictive"),
      alpha = 0.18,
      colour = NA) +
    
    geom_line(
      aes(y = ppc_median,
          group = 1,
          color = "Posterior predictive"),
      linewidth = 1) +
    
    geom_point(
      aes(y = ppc_median,
          color = "Posterior predictive"),
      size = 2.2
    ) +
    
    geom_line(
      aes(y = observed,
          group = 1,
          color = "Observed"),
      linewidth = 1,
      linetype = "dashed"
    ) +
    
    geom_point(
      aes(y = observed,
          color = "Observed"),
      size = 2.2) +
    
    facet_grid(
      gene ~ subtype,
      scales = "free_y",
      labeller = labeller(gene = gene_labels)
    ) +
    
    scale_color_manual(
      values = c(
        "Observed" = "#AD002A",
        "Posterior predictive" = "#00468B"
      )
    ) +
    
    scale_fill_manual(
      values = c(
        "Posterior predictive" = "#00468B")) +
    
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.12)),
      breaks = scales::pretty_breaks(n = 4)
    ) +
    
    labs(
      title = title,
      x = xlab,
      y = "Mean log(counts)",
      color = NULL,
      fill = NULL
    ) +
    
    guides(fill = "none") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(
        size = 15,
        face = "plain"
      ),
      
      legend.position = "right",
      #legend.direction = "horizontal",
      legend.text = element_text(size = 12),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(
        colour = "grey85",
        linewidth = 0.3
      ),
      strip.background = element_rect(
        fill = "grey90",
        colour = "grey80"),
      
      strip.text.y = ggtext::element_markdown(
        size = 12
      ),
      strip.text.x = element_text(size = 12),
      axis.text.x = element_text(
        angle = 30,
        hjust = 1,
        size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 12)
    )
}

cn_ppc_df <- build_cn_ppc_df(rep_genes)

cn_ppc_plot <- p_representative_ppc(
  cn_ppc_df,
  title = "",
  xlab = "Copy-number state"
)

cn_ppc_plot

ggsave("plots/representative_cn_ppc.pdf", cn_ppc_plot, width = 8, height = 9, dpi=400)





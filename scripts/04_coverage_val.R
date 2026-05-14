setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse", "scales", "patchwork", "ggpubr")
sapply(pkgs, require, character.only = TRUE)

### Load data ###
truth_df <- read_csv("results/simulated/sim_truth_nb_de_200.csv", show_col_types = FALSE)
res_df   <- read_csv("results/simulated/sim_res_nb_de_200.csv", show_col_types = FALSE)

merge_cols <- intersect(c("replicate", "gene"), intersect(names(truth_df), names(res_df)))

### Merge truth and posterior summaries ###

merged_df <- truth_df %>%
  inner_join(res_df, by = merge_cols)

### Identify parameters automatically ###

truth_suffix <- "_true"
lower_suffix <- "_q025"
upper_suffix <- "_q975"

truth_params <- names(truth_df) %>%
  keep(~ str_ends(.x, fixed(truth_suffix))) %>%
  str_remove(fixed(truth_suffix))

valid_params <- truth_params[
  paste0(truth_params, lower_suffix) %in% names(res_df) &
    paste0(truth_params, upper_suffix) %in% names(res_df)
]


### Function to compute empirical coverage ###

compute_coverage <- function(df, params, truth_suffix = "_true",
                             lower_suffix = "_q025", upper_suffix = "_q975") {
  
  out <- lapply(params, function(param) {
    truth_col <- paste0(param, truth_suffix)
    low_col   <- paste0(param, lower_suffix)
    high_col  <- paste0(param, upper_suffix)
    
    tmp <- df %>%
      select(all_of(c(truth_col, low_col, high_col))) %>%
      filter(
        !is.na(.data[[truth_col]]),
        !is.na(.data[[low_col]]),
        !is.na(.data[[high_col]])
      )
    
    covered <- tmp[[truth_col]] >= tmp[[low_col]] & tmp[[truth_col]] <= tmp[[high_col]]
    n <- nrow(tmp)
    coverage <- mean(covered)
    se <- sqrt(coverage * (1 - coverage) / n)
    
    tibble(
      parameter = param,
      n = n,
      n_covered = sum(covered),
      n_missed = sum(!covered),
      coverage = coverage,
      se = se
    )
  })
  
  bind_rows(out)
}

coverage_df <- compute_coverage(merged_df, valid_params)

cov_grouped <- coverage_df %>%
  mutate(
    param_group = case_when(
      str_detect(parameter, "^b0_s[12]$") ~ "β baseline",
      str_detect(parameter, "^b_scaling_s[12]$") ~ "β scaling",
      str_detect(parameter, "^b_deviation_s[12]$") ~ "β deviation",
      str_detect(parameter, "^phi$") ~ "Dispersion",
      str_detect(parameter, "^b_noncancer_log$") ~ "β stroma",
      TRUE ~ parameter
    )
  ) %>%
  group_by(param_group) %>%
  summarise(
    n = sum(n, na.rm = TRUE),
    n_covered = sum(n_covered, na.rm = TRUE),
    coverage = n_covered / n,
    .groups = "drop"
  )

# Plot coverage

nominal <- 0.95

# 95% binomial confidence interval around nominal
# using average n just for plotting band
n_ref <- round(mean(cov_grouped$n))
se_nom <- sqrt(nominal * (1 - nominal) / n_ref)
band_low <- nominal - 1.96 * se_nom
band_high <- nominal + 1.96 * se_nom

cov_grouped <- cov_grouped %>%
  mutate(param_group = fct_reorder(param_group, coverage))

p_cov <- ggplot(cov_grouped, aes(x = coverage, y = param_group)) +
  annotate(
    "rect",
    xmin = band_low, xmax = band_high,
    ymin = -Inf, ymax = Inf,
    fill = "#31BCBA", alpha = 0.5
  ) +
  geom_col(fill = "#9E3F71", alpha = 0.5, width = 0.65) +
  geom_vline(xintercept = nominal, linetype = "dashed", linewidth = 1, color = "black") +
  geom_text(
    aes(label = paste0(round(coverage * 100), "%")),
    hjust = -0.2,
    size = 5
  ) +
  scale_x_continuous(
    limits = c(0, 1.02),
    labels = scales::percent_format(accuracy = 1)
  ) +
  labs(
    title = "CI coverage",
    #subtitle = paste0("Nominal ", round(nominal * 100), "% credible interval coverage across simulated datasets"),
    x = "Coverage probability",
    y = NULL
  ) +
  theme_minimal(base_size = 16) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "plain"),
    axis.text.y = element_text(face = "bold")
  )
p_cov

ggsave("plots/coverage.png", p_cov, width = 7.5, height = 4)


### Helper to build one plotting dataframe ###

make_recovery_df <- function(df, truth_col, median_col, low_col, high_col, label) {
  stopifnot(all(c(truth_col, median_col, low_col, high_col) %in% names(df)))
  
  df %>%
    transmute(
      truth = .data[[truth_col]],
      median = .data[[median_col]],
      low = .data[[low_col]],
      high = .data[[high_col]],
      covered = truth >= low & truth <= high,
      parameter = label
    ) %>%
    filter(!is.na(truth), !is.na(median), !is.na(low), !is.na(high))
}

param_specs <- list(
  list(
    label = "β baseline",
    truth_col = "b0_s1_true",
    median_col = "b0_s1_median",
    low_col = "b0_s1_q025",
    high_col = "b0_s1_q975",
    log_scale = FALSE
  ),
  list(
    label = "β scaling",
    truth_col = "b_scaling_s1_true",
    median_col = "b_scaling_s1_median",
    low_col = "b_scaling_s1_q025",
    high_col = "b_scaling_s1_q975",
    log_scale = FALSE
  ),
  list(
    label = "β deviation",
    truth_col = "b_deviation_s1_true",
    median_col = "b_deviation_s1_median",
    low_col = "b_deviation_s1_q025",
    high_col = "b_deviation_s1_q975",
    log_scale = FALSE
  ),
  list(
    label = "Dispersion",
    truth_col = "phi_true",
    median_col = "phi_median",
    low_col = "phi_q025",
    high_col = "phi_q975",
    log_scale = TRUE
  )
)

# Choose replicate to plot

replicate_to_plot <- 1


# rmse_by_rep <- merged_df %>%
#   mutate(
#     rmse_scaling = (b_scaling_s1_median - b_scaling_s1_true)^2,
#     rmse_deviation = (b_deviation_s1_median - b_deviation_s1_true)^2,
#     rmse_baseline = (b0_s1_median - b0_s1_true)^2
#   ) %>%
#   group_by(replicate) %>%
#   summarise(
#     mean_rmse = mean(c(rmse_scaling, rmse_deviation, rmse_baseline), na.rm = TRUE),
#     .groups = "drop"
#   )
#
# target_rmse <- median(rmse_by_rep$mean_rmse, na.rm = TRUE)
# replicate_to_plot <- rmse_by_rep %>%
#   mutate(dist_to_median = abs(mean_rmse - target_rmse)) %>%
#   arrange(dist_to_median) %>%
#   slice(1) %>%
#   pull(replicate)

cat("Using replicate:", replicate_to_plot, "\n")

rep_df <- merged_df %>%
  filter(replicate == replicate_to_plot)


# Build per-parameter data frames

plot_dfs <- lapply(param_specs, function(spec) {
  make_recovery_df(
    rep_df,
    truth_col = spec$truth_col,
    median_col = spec$median_col,
    low_col = spec$low_col,
    high_col = spec$high_col,
    label = spec$label
  )
})

names(plot_dfs) <- sapply(param_specs, `[[`, "label")


# Coverage summary within the chosen replicate

coverage_summary <- bind_rows(plot_dfs) %>%
  group_by(parameter) %>%
  summarise(
    n = n(),
    coverage = mean(covered),
    .groups = "drop"
  ) %>%
  mutate(
    coverage_label = paste0("95% CI coverage: ", round(100 * coverage), "%")
  )

# Plotting helper

make_panel <- function(df, title, log_scale = FALSE) {
  cov_lab <- coverage_summary %>%
    filter(parameter == title) %>%
    pull(coverage_label)
  
  p <- ggplot(df, aes(x = truth, y = median, color = covered)) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0, alpha = 0.18, linewidth = 0.3) +
    geom_point(size = 2.2, alpha = 0.9) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 0.7) +
    scale_color_manual(values = c("FALSE" = "#d81b60", "TRUE" = "#44AA99")) +
    stat_cor(
      data = df,
      mapping = aes(x = truth, y = median),
      method = "pearson",
      label.x.npc = "left",
      label.y.npc = "top",
      output.type = "text",
      inherit.aes = FALSE
    )+
    labs(
      title = paste0(title),
      subtitle = cov_lab,
      x = "True value",
      y = "Posterior median",
      color = "95% CI covers\ntrue value"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "plain"),
      plot.subtitle = element_text(size = 10)
    )
  
  if (log_scale) {
    p <- p +
      scale_x_log10(labels = label_number()) +
      scale_y_log10(labels = label_number())
  }
  
  p
}


# Make panels
p1 <- make_panel(plot_dfs[["β baseline"]], "β baseline", log_scale = FALSE)
p2 <- make_panel(plot_dfs[["β scaling"]], "β scaling", log_scale = FALSE)
p3 <- make_panel(plot_dfs[["β deviation"]], "β deviation", log_scale = FALSE)
p4 <- make_panel(plot_dfs[["Dispersion"]], "Dispersion", log_scale = TRUE)

# Combine parameter panels
right_block <- (p1 | p2) / (p3 | p4)

# Combine into final figure

p_cov_A <- p_cov +
  labs(tag = "A") +
  theme(plot.tag = element_text(size = 16, face = "plain"))

right_block_B <- wrap_elements(right_block) +
  labs(tag = "B") +
  theme(plot.tag = element_text(size = 16, face = "plain"))

final_plot <- p_cov_A | right_block_B
final_plot

ggsave(
  filename = paste0("plots/parameters_recovery.png"),
  plot = final_plot,
  width = 15.0,
  height = 10,
  dpi = 400
)



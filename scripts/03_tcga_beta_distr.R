setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse")
sapply(pkgs, require, character.only = TRUE)

### Load data ###

res_tcga <- read.csv("results/tcga/lung_res_nb_de.csv") 

res_tcga <- res_tcga %>%
  dplyr::filter(fit_flag == "ok")   

# Collect all β₀, β₁, β₂ values across genes & subtypes.
# We pool across subtypes because we want a generic prior for a subtype-specific β

# Baseline β0 (tumor log expression at CN=2)
b0_all <- c(res_tcga$b0_s1_median,
            res_tcga$b0_s2_median)

# Dosage-scaling β1
b1_all <- c(res_tcga$b_scaling_s1_median,
            res_tcga$b_scaling_s2_median)

# Dosage-deviation β2
b2_all <- c(res_tcga$b_deviation_s1_median,
            res_tcga$b_deviation_s2_median)

# Compute robust summaries (for priors)
# Use median + MAD (robust to outliers) rather than plain mean/SD

b0_med <- median(b0_all, na.rm = TRUE)
b0_mad <- mad(b0_all, na.rm = TRUE)     # robust SD-ish

b1_med <- median(b1_all, na.rm = TRUE)
b1_mad <- mad(b1_all, na.rm = TRUE)

b2_med <- median(b2_all, na.rm = TRUE)
b2_mad <- mad(b2_all, na.rm = TRUE)

prior_b0_mu <- b0_med
prior_b0_sd <- 1.5 * b0_mad

prior_b1_mu <- b1_med
prior_b1_sd <- 1.5 * b1_mad

prior_b2_mu <- b2_med
prior_b2_sd <- 1.5 * b2_mad

df_summary <- data.frame(
  param = c("b0", "b1", "b2"),
  median = c(b0_med, b1_med, b2_med),
  mad    = c(b0_mad, b1_mad, b2_mad),
  prior_sd = c(prior_b0_sd, prior_b1_sd, prior_b2_sd)
)

# Plot

trim_vec <- function(x, probs = c(0.1, 0.90)) {
  q <- quantile(x, probs = probs, na.rm = TRUE)
  x[x >= q[1] & x <= q[2]]
}

beta_df <- bind_rows(
  tibble(
    param = "β0 (baseline)",
    value = trim_vec(b0_all, probs = c(0.1, 0.90))
  ),
  tibble(
    param = "β1 (scaling)",
    value = trim_vec(b1_all, probs = c(0.1, 0.90))
  ),
  tibble(
    param = "β2 (deviation)",
    value = trim_vec(b2_all, probs = c(0.1, 0.90))
  )
)

beta_meds <- beta_df %>%
  group_by(param) %>%
  summarise(median = median(value, na.rm = TRUE), .groups = "drop")

p_hist <- ggplot(beta_df, aes(x = value)) +
  geom_histogram(bins = 30, colour = "grey80", fill = "lightblue3") +
  geom_vline(data = beta_meds,
             aes(xintercept = median),
             colour = "red", 
             linewidth = 0.8,
             linetype = "dotted") +
  facet_wrap(~ param, scales = "free_x", nrow = 1) +
  labs(
    x = "Beta coefficient value",
    y = "Frequency",
    title = ""
  ) +
  theme_bw() +
  theme(
    strip.background = element_rect(fill = "grey85"),
    strip.text = element_text(size = 12),
    plot.title = element_text(hjust = 0.5)
  )
p_hist

ggsave("plots/hist_beta_tcga.png",
       plot = p_hist, dpi = 400, width = 8, height = 3.0)




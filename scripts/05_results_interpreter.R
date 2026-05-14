setwd("/Users/katsiarynadavydzenka/Documents/PhD_AI/DECONVEILp_analysis")

pkgs <- c("tidyverse", "forcats", "stringr", "scales", "ggalluvial", "patchwork", "clusterProfiler",
          "org.Hs.eg.db")
sapply(pkgs, require, character.only = TRUE)

### Load data ###

data_crc <- read.csv("CRC/data/stan_model_test/crc_joint_long_de_cohort.csv")

res_crc <- read.csv("results/crc/crc_res_interpreted_cohort.csv") 
res_crc <- res_crc %>%
  filter(
    response_class_MSS != "",
    response_class_MSI != ""
  )

#data_unique <- data_crc %>%
  #distinct(sampleID, subtype) %>%
  #count(subtype, name = "n_samples")

### Helpers ###

.default_class_levels <- c(
  "DSG", "DCG", "HYPER", "Mixed",
  "DIG", "UNC-lowCN", "UNC-amb"
)

.default_transition_levels <- c(
  "null", "proportional", "buffered", "overcomp", "hyper", "weak"
)

.check_required_cols <- function(df, cols) {
  miss <- setdiff(cols, colnames(df))
  if (length(miss) > 0) {
    stop("Missing required columns: ", paste(miss, collapse = ", "), call. = FALSE)
  }
}

get_available_subtypes <- function(df) {
  rc <- grep("^response_class_", colnames(df), value = TRUE)
  sub("^response_class_", "", rc)
}

make_class_long <- function(df) {
  rc_cols <- grep("^response_class_", colnames(df), value = TRUE)
  .check_required_cols(df, rc_cols)
  
  df %>%
    dplyr::select(gene, all_of(rc_cols)) %>%
    pivot_longer(
      cols = starts_with("response_class_"),
      names_to = "subtype",
      values_to = "response_class"
    ) %>%
    mutate(
      subtype = sub("^response_class_", "", subtype),
      response_class = factor(response_class, levels = .default_class_levels)
    )
}

make_transition_long <- function(df) {
  tr_cols <- grep("^transition_2to[134]_", colnames(df), value = TRUE)
  
  .check_required_cols(df, c("gene", tr_cols))
  
  df %>%
    select(gene, all_of(tr_cols)) %>%
    pivot_longer(
      cols = -gene,
      names_to = "name",
      values_to = "pattern"
    ) %>%
    mutate(
      transition = stringr::str_extract(name, "2to[134]"),
      subtype = sub("^transition_2to[134]_", "", name),
      pattern = factor(pattern, levels = .default_transition_levels)
    ) %>%
    dplyr::select(gene, subtype, transition, pattern)
}

make_ci_long <- function(df) {
  ci_cols <- grep("^ci_2to[134]_", colnames(df), value = TRUE)
  .check_required_cols(df, ci_cols)
  
  df %>%
    dplyr::select(gene, all_of(ci_cols)) %>%
    pivot_longer(
      cols = -gene,
      names_to = "name",
      values_to = "ci"
    ) %>%
    mutate(
      transition = str_extract(name, "2to[134]"),
      subtype = str_replace(name, "^ci_2to[134]_", "")
    ) %>%
    dplyr::select(gene, subtype, transition, ci)
}

make_fraccn_long <- function(df) {
  frac_cols <- grep("^fracCN_2to[134]_median_", colnames(df), value = TRUE)
  .check_required_cols(df, frac_cols)
  
  df %>%
    dplyr::select(gene, all_of(frac_cols)) %>%
    pivot_longer(
      cols = -gene,
      names_to = "name",
      values_to = "fracCN"
    ) %>%
    mutate(
      transition = str_extract(name, "2to[134]"),
      subtype = str_replace(name, "^fracCN_2to[134]_median_", "")
    ) %>%
    dplyr::select(gene, subtype, transition, fracCN)
}

make_support_long <- function(df) {
  support_cols <- grep("^(gain|loss|amp)_supported_", colnames(df), value = TRUE)
  .check_required_cols(df, support_cols)
  
  df %>%
    dplyr::select(gene, all_of(support_cols)) %>%
    pivot_longer(
      cols = -gene,
      names_to = "name",
      values_to = "supported"
    ) %>%
    mutate(
      transition = case_when(
        str_detect(name, "^loss_supported_") ~ "2to1",
        str_detect(name, "^gain_supported_") ~ "2to3",
        str_detect(name, "^amp_supported_")  ~ "2to4",
        TRUE ~ NA_character_
      ),
      subtype = sub("^(gain|loss|amp)_supported_", "", name)
    ) %>%
    select(gene, subtype, transition, supported)
}


# class composition by subtype

p_ploidy_distribution <- function(df) {
 
  required_cols <- c("sampleID", "subtype", "ploidy")
  missing_cols <- setdiff(required_cols, colnames(df))
  
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  # one ploidy value per sample
  dat <- df %>%
    distinct(sampleID, subtype, ploidy) %>%
    filter(is.finite(ploidy))
  
  ggplot(dat, aes(x = ploidy, fill = subtype)) +
    geom_histogram(
      bins = 30,
      color = "white",
      alpha = 0.8
    ) +
    facet_wrap(~subtype, ncol = 1, scales = "free_y") +
    scale_fill_manual(values = c(
      "MSS" = "#2C7FB8",
      "MSI" = "#D7191C"
    )) +
    scale_x_continuous(
      breaks = 0:6,
      limits = c(0, 6)
    )+
    labs(
      x = "Tumour ploidy",
      y = "Number of samples",
      fill = "Subtype",
      title = ""
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      strip.text = element_text(face = "plain"),
      legend.position = "bottom"
    )
}


p_class_composition <- function(df, proportional = TRUE) {
  dat <- make_class_long(df) %>%
    count(subtype, response_class, name = "n", .drop = FALSE) %>%
    group_by(subtype) %>%
    mutate(prop = n / sum(n, na.rm = TRUE)) %>%
    ungroup()
  
  # class colors
  class_colors <- c(
    "DSG" = "#90353B",        
    "DCG" = "#e27e00",       
    "HYPER" = "#00887D",     
    "Mixed" = "#9467BD",      
    "DIG" = "#C49C94",       
    "UNC-lowCN" = "#C7C7C7",  
    "UNC-amb" = "#cac27e"
  )
  
  class_order <- c(
    "DSG", "DCG", "HYPER", "Mixed", 
    "DIG", "UNC-lowCN", "UNC-amb"
  )
  
  dat <- dat %>%
    mutate(response_class = factor(response_class, levels = class_order))
  
  ggplot(dat, aes(x = subtype, y = if (proportional) prop else n, fill = response_class)) +
    geom_col(width = 0.75, color = "white") +
    
    scale_fill_manual(values = class_colors, drop = FALSE) +
    
    scale_y_continuous(
      labels = if (proportional) percent_format() else comma_format()
    ) +
    
    labs(
      x = NULL,
      y = if (proportional) "Proportion of genes" else "Number of genes",
      fill = "Gene-dosage class"
    ) +
    
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(face = "plain"),
      legend.position = "right"
    )
}


# MSS vs MSI rewiring heatmap

#p_rewiring_heatmap <- function(df) {
#  .check_required_cols(df, c("response_class_MSS", "response_class_MSI"))
#  
#  dat <- df %>%
#    count(response_class_MSS, response_class_MSI, name = "n") %>%
#    mutate(
#      response_class_MSS = factor(response_class_MSS, levels = .default_class_levels),
#      response_class_MSI = factor(response_class_MSI, levels = .default_class_levels)
#    )
  
#  ggplot(dat, aes(x = response_class_MSS, y = response_class_MSI, fill = n)) +
#    geom_tile(color = "white") +
#    geom_text(aes(label = n), size = 3) +
#    labs(
#      x = "MSS class",
#      y = "MSI class",
#      fill = "Genes",
#      title = "Subtype-specific rewiring of gene-dosage response"
#    ) +
#    theme_bw(base_size = 12) +
#    theme(
#      axis.text.x = element_text(angle = 45, hjust = 1),
#      panel.grid = element_blank()
#    )
#}

p_rewiring_alluvial <- function(df,
                                min_n = 50,
                                min_prop = NULL) {
  
  class_order <- c("DSG", "DCG", "HYPER", "Mixed", "UNC")
  
  collapse_unc <- function(x) {
    dplyr::case_when(
      x %in% c("DIG", "UNC-lowCN", "UNC-amb", "UNC") ~ "UNC",
      TRUE ~ x
    )
  }
  
  dat <- df %>%
    mutate(
      MSS = collapse_unc(response_class_MSS),
      MSI = collapse_unc(response_class_MSI)
    ) %>%
    count(MSS, MSI, name = "n") %>%
    mutate(prop = n / sum(n))
  
  if (!is.null(min_prop)) {
    dat <- dat %>% filter(prop >= min_prop)
  } else {
    dat <- dat %>% filter(n >= min_n)
  }
  
  dat <- dat %>%
    mutate(
      MSS = factor(MSS, levels = class_order),
      MSI = factor(MSI, levels = class_order)
    ) %>%
    arrange(MSS, MSI)
  
  ggplot(dat, aes(axis1 = MSS, axis2 = MSI, y = n)) +
    ggalluvial::geom_alluvium(aes(fill = MSS), alpha = 0.75, width = 0.18, color = NA) +
    ggalluvial::geom_stratum(width = 0.22, fill = "grey85", color = "grey35") +
    geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 5) +
    scale_x_discrete(limits = c("MSS", "MSI"), expand = c(0.08, 0.08)) +
    scale_fill_manual(
      values = c(
        DSG = "#90353B",
        DCG = "#e27e00",
        HYPER = "#00887D",
        Mixed = "#9467BD",
        UNC = "#7b92a8"
      ),
      drop = FALSE
    ) +
    labs(
      x = NULL,
      y = "Number of genes",
      fill = "Gene-dosage class"
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(size = 13, face = "plain"),
      legend.position = "right"
    )
}


p_ci_region_prop <- function(df) {
  dat <- make_ci_long(df) %>%
    filter(is.finite(ci)) %>%
    mutate(
      region = case_when(
        transition %in% c("2to3", "2to4") & ci < -1.0 ~ "overcomp",
        transition %in% c("2to3", "2to4") & ci >= -1.0 & ci < -0.1 ~ "buffered",
        transition %in% c("2to3", "2to4") & ci >= -0.1 & ci <= 0.1 ~ "proportional",
        transition %in% c("2to3", "2to4") & ci > 0.5 ~ "hyper",
        transition == "2to1" & ci > 1.0 ~ "overcomp",
        transition == "2to1" & ci > 0.1 & ci <= 1.0 ~ "buffered",
        transition == "2to1" & ci >= -0.1 & ci <= 0.1 ~ "proportional",
        transition == "2to1" & ci < -0.5 ~ "hyper",
        TRUE ~ "other"
      ),
      
      # logical ordering
      region = factor(
        region,
        levels = c("overcomp", "buffered", "proportional", "hyper", "other")
      )
    ) %>%
    count(subtype, transition, region, name = "n") %>%
    group_by(subtype, transition) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup()
  
  ci_colors <- c(
    "overcomp"     = "#2C7BB6",
    "buffered"     = "#FDAE61",
    "proportional" = "#90353B",
    "hyper"        = "#00887D",
    "other"        = "grey80"
  )
  
  ggplot(dat, aes(x = transition, y = prop, fill = region)) +
    geom_col(color = "white", width = 0.75) +
    
    scale_fill_manual(values = ci_colors, drop = FALSE) +
    
    scale_y_continuous(labels = percent_format()) +
    facet_wrap(~subtype) +
    labs(
      x = "CN transition",
      y = "Proportion of genes",
      fill = "CI region",
      title = ""
    ) +
    
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major.x = element_blank(),
      axis.text.x = element_text(face = "plain"),
      legend.position = "right"
    )
}

p_ci_summary <- function(df,
                         y_limits = c(-1.1, 1.1),
                         show_legend = TRUE) {
  # Summary statistics
  dat <- make_ci_long(df) %>%
    filter(is.finite(ci)) %>%
    mutate(
      transition = factor(transition, levels = c("2to1", "2to3", "2to4")),
      subtype = factor(subtype, levels = c("MSI", "MSS"))
    ) %>%
    group_by(subtype, transition) %>%
    summarise(
      q25 = quantile(ci, 0.25, na.rm = TRUE),
      med = median(ci, na.rm = TRUE),
      q75 = quantile(ci, 0.75, na.rm = TRUE),
      .groups = "drop"
    )
  
  # Transition-specific shaded regions
  # 2to1 (loss): buffered > 0.1, hyper < -0.5, proportional around 0
  # 2to3/2to4 (gain/amp): buffered 0.1 to 0.5, hyper > 0.5, proportional around 0
  ci_regions <- bind_rows(
    tibble(
      transition = "2to1",
      ymin = c(-0.2, 0.2),
      ymax = c( 0.2, 1.0),
      region = c("proportional", "buffered")
    ),
    tibble(
      transition = "2to1",
      ymin = c(-1.0),
      ymax = c(-0.5),
      region = c("hyper")
    ),
    tibble(
      transition = "2to1",
      ymin = c(-0.5),
      ymax = c(-0.2),
      region = c("buffered")
    ),
    tibble(
      transition = c("2to3", "2to3", "2to3", "2to4", "2to4", "2to4"),
      ymin = c(-0.2, 0.2, 0.5, -0.2, 0.2, 0.5),
      ymax = c( 0.2, 0.5, 1.0,  0.2, 0.5, 1.0),
      region = c("proportional", "buffered", "hyper",
                 "proportional", "buffered", "hyper")
    )
  ) %>%
    mutate(transition = factor(transition, levels = c("2to1", "2to3", "2to4")))
  
  # Threshold lines
  ref_lines <- tibble(y = c(-1.0, -0.5, -0.2, 0.2, 0.5, 1.0))
  
  p <- ggplot(dat, aes(x = subtype, y = med)) +
    geom_rect(
      data = ci_regions,
      aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax, fill = region),
      inherit.aes = FALSE,
      alpha = 0.2
    ) +
    geom_hline(
      data = ref_lines,
      aes(yintercept = y),
      inherit.aes = FALSE,
      linetype = "dotted",
      linewidth = 0.4,
      color = "grey45"
    ) +
    geom_errorbar(
      aes(ymin = q25, ymax = q75),
      width = 0.08,
      linewidth = 0.8,
      color = "black"
    ) +
    geom_point(
      size = 3,
      color = "black"
    ) +
    facet_wrap(~transition, nrow = 1) +
    coord_cartesian(ylim = y_limits, clip = "off") +
    scale_fill_manual(
      values = c(
        proportional = "#90353B",
        buffered = "#FDAE61",
        hyper = "#00887D"
      ),
      breaks = c("proportional", "buffered", "hyper")
    ) +
    scale_y_continuous(
      breaks = c(-1.0, -0.5, -0.2, 0, 0.2, 0.5, 1.0)
    ) +
    labs(
      x = NULL,
      y = "Cancellation index",
      fill = "CI region"
      #title = "Median and IQR of cancellation index"
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey92", color = "grey35"),
      strip.text = element_text(face = "plain"),
      axis.text.x = element_text(face = "plain"),
      plot.title = element_text(face = "palin"),
      legend.position = if (show_legend) "right" else "none"
    )
  
  p
}


# effect size vs support

p_effect_vs_support <- function(df,
                                subtype = c("MSS", "MSI"),
                                transitions = c("2to1", "2to3", "2to4"),
                                effect_threshold = 0.15,
                                trim_quantile = c(0.01, 0.99),
                                point_alpha = 0.5,
                                point_size = 1.4) {
  subtype <- match.arg(subtype)
  
  class_col <- paste0("response_class_", subtype)
  
  .check_required_cols(df, c("gene", class_col))
  
  # long format across transitions
  dat_list <- lapply(transitions, function(tr) {
    
    frac_col <- paste0("fracCN_", tr, "_median_", subtype)
    
    supp_col <- switch(
      tr,
      "2to1" = paste0("loss_supported_", subtype),
      "2to3" = paste0("gain_supported_", subtype),
      "2to4" = paste0("amp_supported_", subtype)
    )
    
    .check_required_cols(df, c(frac_col, supp_col))
    
    df %>%
      transmute(
        gene = gene,
        transition = tr,
        fracCN = .data[[frac_col]],
        supported_raw = .data[[supp_col]],
        response_class = .data[[class_col]]
      )
  })
  
  dat <- bind_rows(dat_list) %>%
    filter(is.finite(fracCN), !is.na(response_class)) %>%
    mutate(
      supported = case_when(
        supported_raw %in% c(TRUE, "TRUE", "True", "Yes", "yes", 1) ~ TRUE,
        supported_raw %in% c(FALSE, "FALSE", "False", "No", "no", 0) ~ FALSE,
        TRUE ~ NA
      )
    ) %>%
    filter(!is.na(supported)) %>%
    mutate(
      supported_label = factor(if_else(supported, "Yes", "No"), levels = c("No", "Yes")),
      transition = factor(transition, levels = transitions),
      x_asinh = asinh(fracCN)
    )
  
  # Outlier trimming 
  qlims <- quantile(dat$fracCN, trim_quantile, na.rm = TRUE)
  
  dat <- dat %>%
    filter(fracCN >= qlims[1], fracCN <= qlims[2])
  
  # Axis breaks
  x_breaks_raw <- pretty(dat$fracCN, n = 6)
  
  ggplot(dat, aes(x = asinh(fracCN), y = supported_label, color = response_class)) +
    
    # Small-effect band
    annotate(
      "rect",
      xmin = asinh(-effect_threshold),
      xmax = asinh(effect_threshold),
      ymin = -Inf,
      ymax = Inf,
      alpha = 0.06,
      fill = "grey55"
    ) +
    
    # Threshold lines
    geom_vline(
      xintercept = asinh(c(-effect_threshold, effect_threshold)),
      linetype = "dotted",
      linewidth = 0.5,
      color = "grey30"
    ) +
    
    # Points
    geom_jitter(
      height = 0.08,
      width = 0,
      alpha = point_alpha,
      size = point_size
    ) +
    
    # Facet by transition
    facet_wrap(~transition, scales = "free_x") +
    
    scale_x_continuous(
      breaks = asinh(x_breaks_raw),
      labels = label_number(accuracy = 0.1)(x_breaks_raw)
    ) +
    
    scale_color_manual(
      values = c(
        "DSG" = "#90353B",
        "DCG" = "#e27e00",
        "HYPER" = "#00887D",
        "Mixed" = "#9467BD",
        "DIG" = "#C49C94",
        "UNC-lowCN" = "#C7C7C7",
        "UNC-amb" = "#cac27e"
      ),
      drop = FALSE
    ) +
    
    labs(
      x = "Median effect size",
      y = "Supported effect",
      color = "Gene-dosage class",
      title = paste(subtype)
    ) +
    
    theme_bw(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "plain"),
      strip.text = element_text(face = "plain"),
      legend.position = "right"
    )
}

# rewiring volcano-like plot

p_rewiring_scatter <- function(df,
                               label_genes = NULL,
                               top_n = 15,
                               alpha_nonrewired = 0.3,
                               alpha_rewired = 0.8,
                               point_size = 2.5,
                               use_magnitude_size = FALSE) {
 
  .check_required_cols(df, c(
    "gene", "delta_scaling_median", "delta_dev_median", "rewiring_status"
  ))
  
  dat <- df %>%
    mutate(
      rewiring_status = ifelse(is.na(rewiring_status), "unknown", rewiring_status),
      rewired = rewiring_status != "not_rewired",
      rewiring_magnitude = sqrt(delta_scaling_median^2 + delta_dev_median^2)
    ) %>%
    filter(
      is.finite(delta_scaling_median),
      is.finite(delta_dev_median)
    )
  
  # Choose genes to label:
  # - top by rewiring magnitude among rewired genes
  auto_labels <- dat %>%
    filter(rewired) %>%
    arrange(desc(rewiring_magnitude)) %>%
    slice_head(n = top_n) %>%
    pull(gene)
  
  genes_to_label <- unique(c(label_genes, auto_labels))
  
  lab_dat <- dat %>%
    filter(gene %in% genes_to_label)
  
  rewiring_colors <- c(
    "not_rewired" = "grey75",
    "rewired:scaling" = "#1b9e77",
    "rewired:deviation" = "#d95f02",
    "rewired:scaling+deviation" = "#9467BD",
    "unknown" = "grey40"
  )
  
  p <- ggplot(dat, aes(x = delta_scaling_median, y = delta_dev_median)) +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.4, color = "grey35") +
    geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.4, color = "grey35") +
    labs(
      x = expression(Delta * " scaling median"),
      y = expression(Delta * " deviation median"),
      color = "Rewiring status",
      title = ""
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold")
    )
  
  if (use_magnitude_size) {
    p <- p +
      geom_point(
        aes(color = rewiring_status,
            alpha = rewired,
            size = rewiring_magnitude),
        stroke = 0
      ) +
      scale_size_continuous(name = "Rewiring magnitude")
  } else {
    p <- p +
      geom_point(
        aes(color = rewiring_status, alpha = rewired),
        size = point_size,
        stroke = 0
      )
  }
  
  p <- p +
    scale_color_manual(
      values = rewiring_colors,
      labels = c(
        "not_rewired" = "not rewired",
        "rewired:scaling" = "scaling",
        "rewired:deviation" = "deviation",
        "rewired:scaling+deviation" = "scaling + deviation",
        "unknown" = "unknown"
      ),
      drop = FALSE
    )
    scale_alpha_manual(values = c(`FALSE` = alpha_nonrewired, `TRUE` = alpha_rewired), guide = "none")
  
  # Label genes with ggrepel if available, otherwise geom_text
  if (nrow(lab_dat) > 0) {
    if (requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p +
        ggrepel::geom_text_repel(
          data = lab_dat,
          aes(label = gene),
          size = 3.5,
          max.overlaps = Inf,
          box.padding = 0.35,
          point.padding = 0.2,
          min.segment.length = 0,
          show.legend = FALSE
        )
    } else {
      p <- p +
        geom_text(
          data = lab_dat,
          aes(label = gene),
          size = 3,
          vjust = -0.5,
          show.legend = FALSE
        )
    }
  }
  
  p
}


p_example_gene_fraccn <- function(df,
                                  genes,
                                  regime_labels = NULL,
                                  add_auto_labels = TRUE,
                                  free_y = FALSE,
                                  ncol = 4) {
  
  .check_required_cols(df, c("gene"))
  
  dat <- make_fraccn_long(df) %>%
    filter(gene %in% genes) %>%
    mutate(
      gene = factor(gene, levels = genes),
      transition = factor(transition, levels = c("2to1", "2to3", "2to4")),
      subtype = factor(subtype, levels = c("MSS", "MSI"))
    )
  
  # Build facet labels
  if (!is.null(regime_labels)) {
    # User supplies named vector: c("GNMT"="GNMT\n(DCG-like, rewired)", ...)
    label_map <- regime_labels
  } else if (add_auto_labels) {
    .check_required_cols(df, c(
      "gene", "response_class_MSS", "response_class_MSI", "rewiring_status"
    ))
    
    label_df <- df %>%
      filter(gene %in% genes) %>%
      distinct(gene, response_class_MSS, response_class_MSI, rewiring_status) %>%
      mutate(
        rewiring_label = dplyr::case_when(
          rewiring_status == "not_rewired" ~ "",
          rewiring_status == "rewired:scaling" ~ "",
          rewiring_status == "rewired:deviation" ~ "",
          rewiring_status == "rewired:scaling+deviation" ~ "",
          TRUE ~ rewiring_status
        ),
        class_label = dplyr::case_when(
          response_class_MSS == response_class_MSI ~ response_class_MSS,
          TRUE ~ paste0(response_class_MSS, " / ", response_class_MSI)
        ),
        facet_label = paste0(gene, "\n(", class_label, rewiring_label, ")")
      )
    
    label_map <- setNames(label_df$facet_label, label_df$gene)
  } else {
    label_map <- setNames(as.character(genes), genes)
  }
  
  dat <- dat %>%
    mutate(
      gene_label = factor(label_map[as.character(gene)], levels = label_map[genes])
    )
  
  subtype_colors <- c(
    "MSS" = "#2C7FB8",
    "MSI" = "#D7191C"
  )
  
  ggplot(
    dat,
    aes(
      x = transition,
      y = fracCN,
      group = subtype,
      color = subtype,
      linetype = subtype
    )
  ) +
    geom_hline(yintercept = 0, linetype = "dotted", linewidth = 0.45, color = "grey40") +
    geom_line(linewidth = 1.0) +
    geom_point(size = 2.8) +
    facet_wrap(~gene_label, scales = if (free_y) "free_y" else "fixed", ncol = ncol) +
    scale_color_manual(values = subtype_colors) +
    scale_linetype_manual(values = c("MSS" = "solid", "MSI" = "22")) +
    labs(
      x = "CN transition",
      y = "Median fractional change",
      color = "Subtype",
      linetype = "Subtype"
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_blank(),
      strip.background = element_rect(fill = "grey92", color = "grey35"),
      strip.text = element_text(face = "plain", size = 11),
      axis.text.x = element_text(face = "plain"),
      legend.position = "bottom",
      legend.title = element_text(face = "plain")
    )
}

p_de_vs_rewiring <- function(df, mode = c("count", "prop")) {
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(ggplot2)
    library(scales)
  })
  
  mode <- match.arg(mode)
  
  .check_required_cols(df, c("de_status", "rewiring_status"))
  
  de_order <- c("DE", "DE-null", "DE-uncertain")
  rew_order <- c(
    "not_rewired",
    "rewired:scaling",
    "rewired:deviation",
    "rewired:scaling+deviation"
  )
  
  rew_labels <- c(
    "not_rewired" = "Not rewired",
    "rewired:scaling" = "Scaling",
    "rewired:deviation" = "Deviation",
    "rewired:scaling+deviation" = "Scaling + deviation"
  )
  
  dat <- df %>%
    mutate(
      de_status = factor(de_status, levels = de_order),
      rewiring_status = factor(rewiring_status, levels = rew_order)
    ) %>%
    count(de_status, rewiring_status, name = "n") %>%
    complete(de_status, rewiring_status, fill = list(n = 0)) %>%
    group_by(de_status) %>%
    mutate(prop = n / sum(n)) %>%
    ungroup() %>%
    mutate(
      rewiring_status_label = factor(
        rew_labels[as.character(rewiring_status)],
        levels = rew_labels[rew_order]
      )
    )
  
  fill_var <- if (mode == "count") "n" else "prop"
  label_var <- if (mode == "count") dat$n else percent(dat$prop, accuracy = 0.1)
  
  ggplot(dat, aes(x = de_status, y = rewiring_status_label, fill = .data[[fill_var]])) +
    geom_tile(color = "white", linewidth = 0.6) +
    geom_text(aes(label = label_var), size = 3.5) +
    scale_fill_gradient(
      low = "white",
      high = "#2C7FB8",
      labels = if (mode == "count") comma_format() else percent_format()
    ) +
    labs(
      x = "Baseline DE status",
      y = "Rewiring status",
      fill = if (mode == "count") "Genes" else "Proportion",
      title = if (mode == "count") {
        ""
      } else {
        ""
      }
    ) +
    theme_bw(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(face = "bold"),
      plot.title = element_text(face = "plain")
    )
}


# Available subtype labels inferred from response_class_* columns
get_available_subtypes(res_crc)

p0 <- p_ploidy_distribution(data_crc)
p0

p1 <- p_class_composition(res_crc)
p1

class_long <- res_crc %>%
  dplyr::select(gene, response_class_MSS, response_class_MSI) %>%
  pivot_longer(
    cols = starts_with("response_class_"),
    names_to = "subtype",
    values_to = "response_class"
  ) %>%
  mutate(subtype = gsub("response_class_", "", subtype))

# overall comparison
tab <- table(class_long$subtype, class_long$response_class)
chisq.test(tab)

# specific HYPER enrichment
hyper_tab <- table(
  class_long$subtype,
  class_long$response_class == "HYPER"
)

fisher.test(hyper_tab)

# for all classes with adjusted p-values
class_tests <- class_long %>%
  distinct(gene, subtype, response_class) %>%
  group_by(response_class) %>%
  summarise(
    p_value = fisher.test(table(
      subtype,
      class_long$response_class == first(response_class)
    ))$p.value,
    .groups = "drop"
  ) %>%
  mutate(p_adj = p.adjust(p_value, method = "BH"))

class_tests



p3 <- p_rewiring_alluvial(res_crc)
p3

p4 <- p_ci_region_prop(res_crc)
p4

p5 <- p_ci_summary(res_crc)
p5

p6 <- p_effect_vs_support(res_crc, subtype = "MSS")
p6

#p7 <- p_dc_type_counts(res_crc)
#p7

p8 <- p_rewiring_scatter(res_crc)
p8


p9 <- p_de_vs_rewiring(res_crc)
p9


dsg <- res_crc %>%
  filter(
    response_class_MSS == "DSG",
    abs(b_dev_median_MSS) < 0.1,
    abs(ci_2to3_MSS) < 0.1,
    abs(ci_2to4_MSS) < 0.1,
    gain_supported_MSS == "True",
    amp_supported_MSS == "True",
    n_aneup > 30
  ) %>%
  arrange(desc(abs(fracCN_2to4_median_MSS)))

dcg <- res_crc %>%
  filter(
    response_class_MSS == "DCG",
    ci_2to3_MSS < -0.2,
    ci_2to4_MSS < -0.2,
    abs(fracCN_2to4_median_MSS) < 0.5,
    gain_supported_MSS == "True" | amp_supported_MSS == "True",
    n_aneup > 30
  ) %>%
  arrange(ci_2to4_MSS)

hyper <- res_crc %>%
  filter(
    response_class_MSS == "HYPER",
    ci_2to4_MSS > 0.5,
    fracCN_2to4_median_MSS > 1,
    amp_supported_MSS == "True",
    n_aneup > 30
  ) %>%
  arrange(desc(fracCN_2to4_median_MSS))

mixed <- res_crc %>%
  filter(
    response_class_MSS == "Mixed",
    (
      ci_2to1_MSS < -0.2 &
        ci_2to4_MSS > 0.5
    ) |
      (
        transition_2to1_MSS != transition_2to4_MSS
      ),
    n_aneup > 30
  )

genes <- c("BMP2", "FGF23", "TNNC2", "UMODL1")


p10 <- p_example_gene_fraccn(res_crc, genes = genes, add_auto_labels = TRUE)
p10

res_crc %>%
  mutate(
    rewiring_mag = sqrt(delta_scaling_median^2 + delta_dev_median^2)
  ) %>%
  select(
    gene,
    rewiring_status,
    rewiring_mag,
    response_class_MSS,
    response_class_MSI,
    fracCN_2to1_median_MSS, fracCN_2to3_median_MSS, fracCN_2to4_median_MSS,
    fracCN_2to1_median_MSI, fracCN_2to3_median_MSI, fracCN_2to4_median_MSI
  ) -> candidates

stable_dsg <- candidates %>%
  filter(
    response_class_MSS == "DSG",
    response_class_MSI == "DSG",
    rewiring_status == "not_rewired"
  ) %>%
  arrange(desc(fracCN_2to4_median_MSS + fracCN_2to4_median_MSI)) %>%
  slice_head(n = 10)

rewired_top <- candidates %>%
  filter(rewiring_status != "not_rewired") %>%
  arrange(desc(rewiring_mag)) %>%
  slice_head(n = 15)

dcg_candidates <- candidates %>%
  filter(response_class_MSS == "DCG" | response_class_MSI == "DCG") %>%
  arrange(desc(rewiring_mag)) %>%
  slice_head(n = 10)

hyper_candidates <- candidates %>%
  filter(response_class_MSS == "HYPER" | response_class_MSI == "HYPER") %>%
  arrange(desc(fracCN_2to4_median_MSS + fracCN_2to4_median_MSI)) %>%
  slice_head(n = 10)


# Fifures

fig1 <- (p0 | p1) +
  plot_annotation(tag_levels = "A")

fig2 <- (p8 | p9) +
  plot_annotation(tag_levels = "A")

fig3 <- (p4 | p5) +
  plot_annotation(tag_levels = "A")


ggsave("plots/rewiring_sankey.png", plot = p3, dpi = 400, width = 7, height = 5)
ggsave("plots/geneprop_bar.png", plot = p1, dpi = 400, width = 5, height = 4)
ggsave("plots/ci_region_bar.png", plot = p4, dpi = 400, width = 7, height = 4)
ggsave("plots/ci_summary.png", plot = p5, dpi = 400, width = 9, height = 4)
ggsave("plots/effect_vs_support.png", plot = p6, dpi = 400, width = 12, height = 5)
ggsave("plots/rewiring_scatter.png", plot = p8, dpi = 400, width = 7, height = 5)
ggsave("plots/de_vs_rewiring.png", plot = p9, dpi = 400, width = 7, height = 5)
ggsave("plots/gene_profiles.pdf", plot = p10, dpi = 400, width = 12, height = 5)

ggsave("plots/fig1.png", plot = fig1, dpi = 400, width = 12, height = 7)
ggsave("plots/fig2.pdf", plot = fig2, dpi = 400, width = 14, height = 5.5)
ggsave("plots/fig3.png", plot = fig3, dpi = 400, width = 15, height = 4.5)

### Enrichment analysis ###

rewired_genes <- res_crc %>%
  filter(rewiring_status != "not_rewired") %>%
  pull(gene) %>%
  unique()

scaling_genes <- res_crc %>%
  filter(rewiring_status == "rewired:scaling") %>%
  pull(gene) %>%
  unique()

deviation_genes <- res_crc %>%
  filter(rewiring_status == "rewired:deviation") %>%
  pull(gene) %>%
  unique()

combined_genes <- res_crc %>%
  filter(rewiring_status == "rewired:scaling+deviation") %>%
  pull(gene) %>%
  unique()

#background_genes <- res_crc %>%
  #pull(gene) %>%
  #unique()

go_rewired <- enrichGO(
  gene          = scaling_genes,
  OrgDb         = org.Hs.eg.db,
  keyType       = "SYMBOL",
  ont           = "BP",
  pAdjustMethod = "BH",
  readable      = TRUE
  #universe = background_genes
)

### GSEA ###

# Ranking statistic: rewiring magnitude

prepare_rewiring_ranks <- function(res_crc,
                                   mode = c("magnitude", "signed_scaling", "signed_deviation")) {
  mode <- match.arg(mode)
  
  required_cols <- c("gene", "delta_scaling_median", "delta_dev_median")
  missing_cols <- setdiff(required_cols, colnames(res_crc))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }
  
  dat <- res_crc %>%
    transmute(
      gene = gene,
      delta_scaling_median = delta_scaling_median,
      delta_dev_median = delta_dev_median
    ) %>%
    filter(
      !is.na(gene),
      is.finite(delta_scaling_median),
      is.finite(delta_dev_median)
    ) %>%
    distinct(gene, .keep_all = TRUE)
  
  dat <- dat %>%
    mutate(
      score = case_when(
        mode == "magnitude" ~ sqrt(delta_scaling_median^2 + delta_dev_median^2),
        mode == "signed_scaling" ~ delta_scaling_median,
        mode == "signed_deviation" ~ delta_dev_median
      )
    ) %>%
    arrange(desc(score))
  
  ranks <- dat$score
  names(ranks) <- dat$gene
  
  ranks <- sort(ranks, decreasing = TRUE)
  
  return(ranks)
}

# Load MSigDB gene sets

get_msigdb_pathways <- function(species = "Homo sapiens",
                                category = "H",
                                subcategory = NULL) {
  msig <- msigdbr::msigdbr(
    species = species,
    category = category,
    subcategory = subcategory
  )
  
  pathways <- msig %>%
    split(x = .$gene_symbol, f = .$gs_name)
  
  return(pathways)
}

run_rewiring_gsea <- function(res_crc,
                              rank_mode = "magnitude",
                              species = "Homo sapiens",
                              category = "H",
                              subcategory = NULL,
                              min_size = 10,
                              max_size = 500,
                              nperm = 10000) {
  ranks <- prepare_rewiring_ranks(res_crc, mode = rank_mode)
  pathways <- get_msigdb_pathways(
    species = species,
    category = category,
    subcategory = subcategory
  )
  
  fgsea_res <- fgsea::fgsea(
    pathways = pathways,
    stats = ranks,
    minSize = min_size,
    maxSize = max_size,
    nperm = nperm
  )
  
  fgsea_res <- fgsea_res %>%
    as_tibble() %>%
    arrange(padj, desc(abs(NES)))
  
  return(fgsea_res)
}

gsea_h_scaling <- run_rewiring_gsea(
  res_crc,
  rank_mode = "signed_scaling",
  category = "H"
)

gsea_h_deviation <- run_rewiring_gsea(
  res_crc,
  rank_mode = "signed_deviation",
  category = "H"
)

top_scaling <- gsea_h_scaling %>%
  filter(pval < 0.05) %>%
  arrange(desc(abs(NES))) %>%
  dplyr::select(pathway, NES, pval, padj) %>%
  slice_head(n = 10)

top_deviation <- gsea_h_deviation %>%
  filter(pval < 0.05) %>%
  arrange(desc(abs(NES))) %>%
  dplyr::select(pathway, NES, pval, padj) %>%
  slice_head(n = 10)

common_terms <- intersect(top_scaling$pathway, top_deviation$pathway)
scaling_only <- setdiff(top_scaling$pathway, top_deviation$pathway)
deviation_only <- setdiff(top_deviation$pathway, top_scaling$pathway)


plot_rewiring_enrichment <- function(top_scaling, top_deviation) {
  
  # standardize expected columns
  req_cols <- c("pathway", "NES", "pval", "padj")
  miss_s <- setdiff(req_cols, colnames(top_scaling))
  miss_d <- setdiff(req_cols, colnames(top_deviation))
 
  scaling_terms   <- unique(top_scaling$pathway)
  deviation_terms <- unique(top_deviation$pathway)
  shared_terms    <- intersect(scaling_terms, deviation_terms)
  scaling_only    <- setdiff(scaling_terms, deviation_terms)
  deviation_only  <- setdiff(deviation_terms, scaling_terms)
  
  scaling_df <- top_scaling %>%
    mutate(component = "Scaling")
  
  deviation_df <- top_deviation %>%
    mutate(component = "Deviation")
  
  dat <- bind_rows(scaling_df, deviation_df) %>%
    mutate(
      category = case_when(
        pathway %in% shared_terms ~ "Shared",
        pathway %in% scaling_only ~ "Scaling only",
        pathway %in% deviation_only ~ "Deviation only",
        TRUE ~ "Other"
      ),
      pathway_clean = pathway %>%
        str_remove("^HALLMARK_") %>%
        str_replace_all("_", " "),
        #str_to_title(),
      significance = -log10(padj)
    ) %>%
    dplyr::select(pathway, pathway_clean, component, NES, pval, padj, significance, category)
  
  # complete missing combinations so private pathways still show blank opposite cell
  dat_full <- dat %>%
    dplyr::select(pathway, pathway_clean, category) %>%
    distinct() %>%
    tidyr::expand_grid(component = c("Scaling", "Deviation")) %>%
    left_join(dat, by = c("pathway", "pathway_clean", "category", "component"))
  
  # order rows by category, then by max |NES|
  row_order <- dat %>%
    group_by(category, pathway_clean) %>%
    summarise(max_abs_nes = max(abs(NES), na.rm = TRUE), .groups = "drop") %>%
    arrange(
      factor(category, levels = c("Shared", "Scaling only", "Deviation only")),
      desc(max_abs_nes)
    ) %>%
    pull(pathway_clean)
  
  dat_full <- dat_full %>%
    mutate(
      category = factor(category, levels = c("Shared", "Scaling only", "Deviation only")),
      pathway_clean = factor(pathway_clean, levels = rev(unique(row_order))),
      component = factor(component, levels = c("Scaling", "Deviation"))
    )
  
  ggplot(dat_full, aes(x = component, y = pathway_clean)) +
    geom_point(
      aes(size = significance, fill = NES),
      shape = 21,
      color = "black",
      stroke = 0.25,
      na.rm = TRUE
    ) +
    facet_grid(category ~ ., scales = "free_y", space = "free_y") +
    scale_fill_gradient2(
      low = "#2C7BB6",
      mid = "white",
      high = "#AA4499",
      midpoint = 0,
      na.value = "grey95",
      name = "NES"
    ) +
    scale_size_continuous(
      range = c(2.5, 9),
      name = expression(-log[10]("adj. p"))
    ) +
    labs(
      x = NULL,
      y = NULL,
      title = ""
    ) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      strip.text.y = element_text(angle = 0, face = "bold"),
      axis.text.x = element_text(face = "bold"),
      axis.text.y = element_text(size = 10),
      plot.title = element_text(face = "bold")
    )
}

p_gsea <- plot_rewiring_enrichment(top_scaling, top_deviation)
p_gsea

ggsave("plots/gsea_h.png", plot = p_gsea, dpi = 400, width = 7, height = 6)

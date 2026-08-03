library(readr)
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)
library(patchwork)
library(scales)

# Funções para fazer as análises

win_barplot <- function(df_win, title_text) {
  df_win <- df_win |>
    tidyr::complete(
      modelo,
      fill = list(wins = 0, win_pct = 0)
    )
  
  ggplot(df_win, aes(x = modelo, y = win_pct, fill = modelo)) +
    geom_col(alpha = 0.95) +
    geom_text(
      aes(label = percent(win_pct / 100, accuracy = 0.1)),
      vjust = -0.25,
      size = 6
    ) +
    scale_fill_viridis_d(option = "viridis") +
    scale_y_continuous(
      limits = c(0, 85),
      labels = percent_format(scale = 1),
      expand = expansion(mult = c(0, 0.05))
    ) +
    labs(x = "Model", y = "Win rate (%)", title = title_text) +
    theme_minimal(base_size = 16) +
    theme(plot.title = element_text(face = "bold", size = 20),
          axis.text.x = element_text(angle = 25, hjust = 1, size=15),
          axis.text.y = element_text(size=15),
          legend.position = "none",
          panel.grid.minor = element_blank())
}

results_analysis <- function(path, scenario, n){
  
  results_aux <- read_csv(path, show_col_types = FALSE)
  results <- results_aux |> filter(n == !!n)
  censoring_proportions <- unique(results$prop_cens)
  
  
  df_cindex <- results |>
    select(sim, n, seed, prop_cens, starts_with("CI")) |>
    pivot_longer(
      cols = starts_with("CI"),
      names_to = "modelo",
      values_to = "cindex",
      names_transform = list(modelo = ~ sub("^CI_", "", .x))
    ) |>
    mutate(
      modelo = case_when(
        modelo == "srm" ~ "SRM",
        modelo == "srm_mtry" ~ "SRM using mtry",
        modelo == "srm_crop_0.2" ~ "SRM using crop = 0.2",
        modelo == "srm_crop_0.3" ~ "SRM using crop = 0.3",
        modelo == "srm_kernel_unico" ~ "Bagging Machines",
        modelo == "linear" ~ "Linear SSVR",
        modelo == "poly" ~ "Polynomial SSVR",
        modelo == "rbf" ~ "Gaussian SSVR",
        modelo == "laplacian" ~ "Laplacian SSVR",
        modelo == "wavelet" ~ "Wavelet SSVR",
        modelo == "cauchy" ~ "Cauchy SSVR",
        TRUE ~ modelo
      )
    )
  
    df_cindex$modelo <- factor(df_cindex$modelo, levels = c("Cauchy SSVR", 
                                                            "Wavelet SSVR",
                                                            "Laplacian SSVR",
                                                            "Gaussian SSVR",
                                                            "Polynomial SSVR",
                                                            "Linear SSVR",
                                                            "SRM using mtry",
                                                            "SRM",
                                                            "SRM using crop = 0.2",
                                                            "SRM using crop = 0.3",
                                                            "Bagging Machines"))
  
  
  df_brier <- results |>
    select(sim, n, seed, prop_cens, starts_with("brier")) |>
    pivot_longer(
      cols = starts_with("brier"),
      names_to = "modelo",
      values_to = "brier",
      names_transform = list(modelo = ~ sub("^brier_", "", .x))
    ) |>
    mutate(
      modelo = case_when(
        modelo == "srm" ~ "SRM",
        modelo == "srm_mtry" ~ "SRM using mtry",
        modelo == "srm_crop_0.2" ~ "SRM using crop = 0.2",
        modelo == "srm_crop_0.3" ~ "SRM using crop = 0.3",
        modelo == "srm_kernel_unico" ~ "Bagging Machines",
        modelo == "linear" ~ "Linear SSVR",
        modelo == "poly" ~ "Polynomial SSVR",
        modelo == "rbf" ~ "Gaussian SSVR",
        modelo == "laplacian" ~ "Laplacian SSVR",
        modelo == "wavelet" ~ "Wavelet SSVR",
        modelo == "cauchy" ~ "Cauchy SSVR",
        TRUE ~ modelo
      )
    )
 
    df_brier$modelo <- factor(df_brier$modelo, levels = c("Cauchy SSVR", 
                                                            "Wavelet SSVR",
                                                            "Laplacian SSVR",
                                                            "Gaussian SSVR",
                                                            "Polynomial SSVR",
                                                            "Linear SSVR",
                                                            "SRM using mtry",
                                                            "SRM",
                                                            "SRM using crop = 0.2",
                                                            "SRM using crop = 0.3",
                                                            "Bagging Machines"))
  
  df_time <- results_aux |>
    select(sim, n, seed, prop_cens, starts_with("time")) |>
    pivot_longer(
      cols = starts_with("time"),
      names_to = "modelo",
      values_to = "time",
      names_transform = list(modelo = ~ sub("^time_", "", .x))
    ) |>
    mutate(
      modelo = case_when(
        modelo == "srm" ~ "SRM",
        modelo == "srm_mtry" ~ "SRM using mtry",
        modelo == "srm_crop_0.2" ~ "SRM using crop = 0.2",
        modelo == "srm_crop_0.3" ~ "SRM using crop = 0.3",
        modelo == "srm_kernel_unico" ~ "Bagging Machines",
        modelo == "linear" ~ "Linear SSVR",
        modelo == "poly" ~ "Polynomial SSVR",
        modelo == "rbf" ~ "Gaussian SSVR",
        modelo == "laplacian" ~ "Laplacian SSVR",
        modelo == "wavelet" ~ "Wavelet SSVR",
        modelo == "cauchy" ~ "Cauchy SSVR",
        modelo == "tuning" ~ "Tuning",
        TRUE ~ modelo
      )
    )
  
    df_time$modelo <- factor(df_time$modelo, levels = c("Cauchy SSVR", 
                                                        "Wavelet SSVR",
                                                        "Laplacian SSVR",
                                                        "Gaussian SSVR",
                                                        "Polynomial SSVR",
                                                        "Linear SSVR",
                                                        "SRM using mtry",
                                                        "SRM",
                                                        "SRM using crop = 0.2",
                                                        "SRM using crop = 0.3",
                                                        "Bagging Machines"))
  
  time_desc_overall <- df_time |>
    group_by(modelo) |>
    summarise(
      n = sum(!is.na(time)),
      mean = mean(time, na.rm = TRUE),
      sd = sd(time, na.rm = TRUE),
      median = median(time, na.rm = TRUE),
      q25 = quantile(time, 0.25, na.rm = TRUE),
      q75 = quantile(time, 0.75, na.rm = TRUE),
      min = min(time, na.rm = TRUE),
      max = max(time, na.rm = TRUE),
      .groups = "drop"
    )
  write_csv(time_desc_overall, 
  paste0("figuras/scenario", scenario, "_time_descriptive_overall.csv"))
  
  for(p in censoring_proportions){
    
    # C-índex boxplot
    p_cindex <- ggplot(df_cindex |> filter(prop_cens == p),
                 aes(x = factor(modelo), y = cindex, fill = factor(modelo))) +
      geom_boxplot(alpha = 0.9, outlier.alpha = 0.5) +
      scale_fill_viridis_d(option = "plasma") +
      labs(x = "Model", y = "C-index",
           title = paste0("C-index with \n censoring proportion = ", p, " and n = ", n)) +
      theme_minimal(base_size = 16) +
      theme(plot.title = element_text(face = "bold", size = 20),
            axis.text.x = element_text(angle = 25, hjust = 1, size=15),
            axis.text.y = element_text(size=15),
            legend.position = "none",
            panel.grid.minor = element_blank()) +
      coord_cartesian(ylim = c(0.2, 0.9))
    
    ggsave(paste0("figuras/scenario", scenario, "_n", n, "_", p, "_cindex.png"), p_cindex)
    
    # Brier score boxplot
    p_brier <- ggplot(df_brier |> filter(prop_cens == p),
                       aes(x = factor(modelo), y = brier, fill = factor(modelo))) +
      geom_boxplot(alpha = 0.9, outlier.alpha = 0.5) +
      scale_fill_viridis_d(option = "plasma") +
      labs(x = "Model", y = "Brier Score",
           title = paste0("Brier Score with \n censoring proportion = ", p, " and n = ", n)) +
      theme_minimal(base_size = 16) +
      theme(plot.title = element_text(face = "bold", size = 20),
            axis.text.x = element_text(angle = 25, hjust = 1, size=15),
            axis.text.y = element_text(size=15),
            legend.position = "none",
            panel.grid.minor = element_blank()) +
      coord_cartesian(ylim = c(0, 0.5))
    
    ggsave(paste0("figuras/scenario", scenario, "_n", n, "_", p, "_brier.png"), p_brier)
    
    # Win rate plot for Cindex
    wr_cindex <- df_cindex |>
      filter(prop_cens == p) |>
      group_by(sim) |>
      mutate(best = max(cindex, na.rm = TRUE)) |>
      filter(cindex == best) |>
      ungroup() |>
      distinct(sim, modelo) |>
      count(modelo, name = "wins") |>
      mutate(win_pct = 100 * wins / sum(wins))
    b_cidx <- win_barplot(wr_cindex, 
                          paste0("Win rate (highest C-index) \n with censoring proportion = ", p, " and n = ", n))
    
    ggsave(paste0("figuras/scenario", scenario, "_n", n, "_", p, "_wr_cindex.png"), b_cidx)
    
    # Win rate plot for Brier Score
    wr_brier <- df_brier |>
      filter(prop_cens == p) |>
      group_by(sim) |>
      mutate(best = min(brier, na.rm = TRUE)) |>
      filter(brier == best) |>
      ungroup() |>
      distinct(sim, modelo) |>
      count(modelo, name = "wins") |>
      mutate(win_pct = 100 * wins / sum(wins))
    b_brier <- win_barplot(wr_brier, 
                          paste0("Win rate (lowest Brier Score) \n with censoring proportion = ", p, " and n = ", n))
    
    ggsave(paste0("figuras/scenario", scenario, "_n", n, "_", p, "_wr_brier.png"), b_brier)
  }
  
  cat("Done!")
}

# Analysis

results_analysis(path = "simulacoes/scripts_simulacoes/resultados_sim_cenario1/todas_simulacoes_n300_n700_cenario1.csv", 
                 scenario = 1, 
                 n = 300)

results_analysis(path = "simulacoes/scripts_simulacoes/resultados_sim_cenario1/todas_simulacoes_n300_n700_cenario1.csv", 
                 scenario = 1, 
                 n = 700)

results_analysis(path = "simulacoes/scripts_simulacoes/resultados_sim_cenario1/todas_simulacoes_cenario1.csv", 
                 scenario = 1, 
                 n = 1000)

######### PACKAGES
library(survival)
library(ggplot2)
library(readr)
library(dplyr)
library(caret)
library(patchwork)

DATA_PATH <- "aplicacao_viarapida/viarapida.xlsm"
RDS_DIR   <- "aplicacao_viarapida/outputs"
FIG_DIR   <- "figuras"

if (!dir.exists(FIG_DIR)) dir.create(FIG_DIR, recursive = TRUE)

dados_raw <- readxl::read_excel(DATA_PATH, sheet = 1, col_names = TRUE)
set.seed(123)

idx <- caret::createDataPartition(dados_raw$DELTA, p = 0.7, list = FALSE)
dados_train_raw <- dados_raw[idx, ]
dados_test_raw  <- dados_raw[-idx, ]


km_df <- function(data, time_col = "TCC", status_col = "DELTA") {
  fit <- survfit(Surv(data[[time_col]], data[[status_col]]) ~ 1, data = data)
  s <- summary(fit)
  data.frame(t = s$time, surv = s$surv, lo = s$lower, hi = s$upper)
}

# Predicted times -> induced survival curve P(T_hat > t)
pred_time_to_surv_df <- function(pred_times, times_grid) {
  t_hat <- as.numeric(pred_times)
  t_hat <- t_hat[is.finite(t_hat) & t_hat >= 0]
  data.frame(
    t = times_grid,
    surv = vapply(times_grid, function(t) mean(t_hat > t), numeric(1))
  )
}

# KM vs induced curve plot
plot_km_vs_pred <- function(df_km, df_pred, title, subtitle) {
  ggplot() +
    geom_ribbon(data = df_km, aes(x = t, ymin = lo, ymax = hi), alpha = 0.12) +
    geom_step(data = df_km, aes(x = t, y = surv), linewidth = 1) +
    geom_step(data = df_pred, aes(x = t, y = surv), linewidth = 1, linetype = 2) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(x = "Time (years)", y = "S(t)", title = title, subtitle = subtitle) +
    theme_minimal(base_size = 12) +
    theme(legend.title = element_blank(),
          plot.title = element_text(face = "bold", size = 20),
          axis.text.x = element_text(angle = 25, hjust = 1, size=15),
          axis.text.y = element_text(size=15),
          legend.position = "none",
          panel.grid.minor = element_blank())
}

# Save helper
save_plot <- function(p, filename, width = 8, height = 5, dpi = 300) {
  ggsave(file.path(FIG_DIR, filename), p, width = width, height = height, dpi = dpi)
}

models_srm <- list(
  "srm_crop_0.2_aplicacao"      = file.path(RDS_DIR, "srm_crop_0.2.RDS"),
  "srm_crop_0.3_aplicacao"      = file.path(RDS_DIR, "srm_crop_0.3.RDS"),
  "srm_aplicacao"               = file.path(RDS_DIR, "srm.RDS"),
  "srm_mtry_aplicacao"        = file.path(RDS_DIR, "srm_mtry.RDS"),
  "srm_single_kernel_aplicacao" = file.path(RDS_DIR, "srm_kernel_unico.RDS")
)

names_srm <- c(
  "SRM (crop = 0.2)",
  "SRM (crop = 0.3)",
  "SRM",
  "SRM (mtry selection)",
  "Bagging machine"
)

key_to_label_srm <- setNames(names_srm, names(models_srm))

df_km_test_raw <- km_df(dados_test_raw, "TCC", "DELTA")
times_grid_raw <- sort(unique(df_km_test_raw$t))

# KM only (raw test)
p_km_raw <- ggplot(df_km_test_raw, aes(x = t, y = surv)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15) +
  geom_step(linewidth = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(x = "Time (years)", y = "S(t)", title = "Empirical Kaplan–Meier Survival Curve (Test Set)") +
  theme_minimal(base_size = 12) +
  theme(legend.title = element_blank(),
        plot.title = element_text(face = "bold", size = 20),
        axis.text.x = element_text(angle = 25, hjust = 1, size=15),
        axis.text.y = element_text(size=15),
        legend.position = "none",
        panel.grid.minor = element_blank())

print(p_km_raw)
save_plot(p_km_raw, "km_empirical_test_raw.png", 8, 5)

plots_srm <- list()
curves_srm <- list()

for (k in names(models_srm)) {
  obj <- readRDS(models_srm[[k]])
  friendly <- key_to_label_srm[[k]]
  
  df_pred <- pred_time_to_surv_df(obj$preds, times_grid_raw)
  
  p <- plot_km_vs_pred(
    df_km = df_km_test_raw,
    df_pred = df_pred,
    title = sprintf("Kaplan–Meier (Test Set) vs Model-Induced Survival\n%s", friendly),
    subtitle = "Model curve: proportion of individuals with predicted T̂ > t"
  )
  
  plots_srm[[k]] <- p
  curves_srm[[k]] <- df_pred %>% mutate(model = friendly)
  
  print(p)
  save_plot(p, paste0("km_vs_", k, ".png"), 8, 5)
}

# SRM 2x2 frame
srm_four <- c("srm_crop_0.2_aplicacao", "srm_crop_0.3_aplicacao", "srm_aplicacao", "srm_mtry_aplicacao")
p_srm_frame <- plots_srm[[srm_four[1]]] +
  plots_srm[[srm_four[2]]] +
  plots_srm[[srm_four[3]]] +
  plots_srm[[srm_four[4]]] +
  plot_layout(ncol = 2)

print(p_srm_frame)
save_plot(p_srm_frame, "frame_srm_four_km_vs_model.png", 14, 10)

# SRM overlay
df_overlay_srm <- bind_rows(
  df_km_test_raw %>% transmute(t = t, surv = surv, model = "Kaplan–Meier"),
  bind_rows(curves_srm)
)

df_overlay_srm$model <- factor(df_overlay_srm$model, levels = c("Kaplan–Meier", names_srm))

p_srm_overlay <- ggplot(df_overlay_srm, aes(x = t, y = surv, linetype = model, color = model)) +
  geom_step(linewidth = 1) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Time (years)",
    y = "S(t)",
    title = "Empirical Kaplan–Meier vs SRM Model-Induced Survival Curves",
    subtitle = "Estimated curves are induced by predicted survival times: P(T̂ > t)"
  ) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom") +
  theme(legend.title = element_blank())

print(p_srm_overlay)
save_plot(p_srm_overlay, "all_curves_empirical_and_estimated_srm.png", 12, 7)
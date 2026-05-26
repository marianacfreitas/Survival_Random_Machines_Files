#########################################
### Configuracao e utilitarios ##########
#########################################
# remotes::install_github("prdm0/FastSurvivalSVM", force = TRUE)

required_packages <- c(
  "readxl", "readr", "janitor", "survival", "survminer",
  "caret", "dplyr", "tidyr", "purrr", "stringr", "forcats", "ggplot2", "readr", "tibble", 
  "FastSurvivalSVM", "purrr",
  "mirai","carrier","microbenchmark", "pec"
)
 
invisible(lapply(required_packages, library, character.only = TRUE))


source("aplicacao_viarapida/srm_setup_application.R")

#########################################
### Leitura e preparacao dos dados ######
#########################################

dados <- readxl::read_excel("aplicacao_viarapida/viarapida.xlsm", sheet = 1, col_names = TRUE)
dados <- janitor::clean_names(dados)
 
dados <- dados %>% 
  select(-raca) %>%
  rename(tempo = tcc, 
         cens = delta)

X <- model.matrix(~ . - tempo - cens - 1, data = dados)

dados <- cbind(tempo = dados$tempo, cens = dados$cens, X)
dados <- as.data.frame(dados)

set.seed(123)

idx <- caret::createDataPartition(dados$cens, p = 0.7, list=FALSE)
dados_train <- dados[idx, ]
dados_test  <- dados[-idx, ]

# For Brier score
times_eval <- as.numeric(
  quantile(
    dados_train$tempo,
    probs = seq(0.1, 0.9, by = 0.1),
    na.rm = TRUE
  )
)
times_eval <- times_eval[times_eval > 0 & times_eval < max(dados_test$tempo)]

#########################################
### SVM  - setups                  ######
#########################################

n_cores <- parallel::detectCores()
initial_seed <- 2402

kernel_mix <- list(
  linear = list(kernel = "linear", rank_ratio = 0),
  rbf = list(kernel = "rbf", rank_ratio = 0),
  polynomial = list(kernel = "polynomial", rank_ratio = 0),
  laplacian = list(kernel = "laplacian", rank_ratio = 0),
  wavelet = list(rank_ratio = 0),
  cauchy = list(rank_ratio = 0)
)



param_grids <- list(
  linear = list(alpha = seq(0.5, 2, 0.5)),
  rbf = list(alpha = seq(0.5, 2, 0.5), gamma = seq(0.5, 2, 0.5)),
  wavelet = list(kernel = grid_kernel(my_wavelet, A = c(0.125, 0.25, 0.5, 1, 2, 4, 8),
                                      alpha  = seq(0.5, 2, 0.5), gamma = seq(0.5, 2, 0.5)),
                 alpha  = seq(0.5, 2, 0.5), gamma = seq(0.5, 2, 0.5)),
  cauchy = list(kernel = grid_kernel(my_cauchy, gamma = seq(0.5, 2, 0.5)),
                alpha = seq(0.5, 2, 0.5)),
  laplacian = list(alpha = seq(0.5, 2, 0.5), gamma = seq(0.5, 2, 0.5)),
  polynomial = list(alpha = seq(0.5, 2, 0.5),
                    gamma = seq(0.5, 2, 0.5),
                    coef0 = seq(0.5, 2, 0.5),
                    degree = 2:7)
)

# Wrapper individual random_machines
safe_random_machines <- function(...) {
  tryCatch(
    random_machines(...),
    error = function(e) {
      message(">> ERRO interno no random_machines(): ", e$message)
      list(preds = NULL, model = NULL)
    }
  )
}

#########################################
### SVM  - tuning                  ######
#########################################
mb_tuning <- microbenchmark({
  tuned_list <- tune_random_machines(
    data = dados_train, cv = 3, kernel_mix = kernel_mix,
    param_grids = param_grids, time_col = "tempo", delta_col = "cens",
    cores = n_cores
  )
}, times = 1L)
time_tuning <- mb_tuning$time / 1e9
 
final_kernels <- as_kernels(tuned_list, kernel_mix)
saveRDS(final_kernels, "aplicacao_viarapida/outputs/kernels_tunados.RDS")

#########################################
### SVM  - SVM individuals         ######
#########################################
## linear
mb_linear <- microbenchmark({
  fit_linear <- fastsvm(
    data = dados_train,
    time_col="tempo", delta_col="cens",
    kernel="linear",
    alpha=tuned_list$linear$best_params$alpha,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_linear <- mb_linear$time / 1e9

saveRDS(fit_linear, "aplicacao_viarapida/outputs/linear.RDS")

CI_linear <- score(fit_linear, dados_test)
SE_linear <- calc_sq_error_events(predict(fit_linear, dados_test),
                                  dados_test$tempo,
                                  dados_test$cens)
brier_linear <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_linear, dados_test)),
  times_eval = times_eval
)

## polynomial
mb_poly <- microbenchmark({
  fit_poly <- fastsvm(
    data=dados_train,
    time_col="tempo", delta_col="cens",
    kernel="polynomial",
    alpha=tuned_list$polynomial$best_params$alpha,
    gamma=tuned_list$polynomial$best_params$gamma,
    coef0=tuned_list$polynomial$best_params$coef0,
    degree=tuned_list$polynomial$best_params$degree,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_poly <- mb_poly$time / 1e9

saveRDS(fit_poly, "aplicacao_viarapida/outputs/poly.RDS")

CI_poly <- score(fit_poly, dados_test)
SE_poly <- calc_sq_error_events(predict(fit_poly, dados_test),
                                dados_test$tempo,
                                dados_test$cens)
brier_poly <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_poly, dados_test)),
  times_eval = times_eval
)

## RBF
mb_rbf <- microbenchmark({
  fit_rbf <- fastsvm(
    data=dados_train,
    time_col="tempo", delta_col="cens",
    kernel="rbf",
    alpha=tuned_list$rbf$best_params$alpha,
    gamma=tuned_list$rbf$best_params$gamma,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_rbf <- mb_rbf$time / 1e9

saveRDS(fit_rbf, "aplicacao_viarapida/outputs/rbf.RDS")

CI_rbf <- score(fit_rbf, dados_test)
SE_rbf <- calc_sq_error_events(predict(fit_rbf, dados_test),
                               dados_test$tempo,
                               dados_test$cens)
brier_rbf <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_rbf, dados_test)),
  times_eval = times_eval
)


## Laplacian
mb_laplacian <- microbenchmark({
  fit_laplacian <- fastsvm(
    data=dados_train,
    time_col="tempo", delta_col="cens",
    kernel="laplacian",
    alpha=tuned_list$laplacian$best_params$alpha,
    gamma=tuned_list$laplacian$best_params$gamma,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_laplacian <- mb_laplacian$time / 1e9

saveRDS(fit_laplacian, "aplicacao_viarapida/outputs/laplacian.RDS")

CI_laplacian <- score(fit_laplacian, dados_test)
SE_laplacian <- calc_sq_error_events(predict(fit_laplacian, dados_test),
                                     dados_test$tempo,
                                     dados_test$cens)
brier_laplacian <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_laplacian, dados_test)),
  times_eval = times_eval
)


## Wavelet
mb_wavelet <- microbenchmark({
  fit_wavelet <- fastsvm(
    data=dados_train,
    time_col="tempo", delta_col="cens",
    kernel=function(x,z)
      my_wavelet(x,z,A=tuned_list$wavelet$best_params$kernel$A,
                 alpha = tuned_list$wavelet$best_params$kernel$alpha,
                 gamma = tuned_list$wavelet$best_params$kernel$gamma),
    alpha=tuned_list$wavelet$best_params$alpha,
    gamma=tuned_list$wavelet$best_params$gamma,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_wavelet <- mb_wavelet$time / 1e9

saveRDS(fit_wavelet, "aplicacao_viarapida/outputs/wavelet.RDS")

CI_wavelet <- score(fit_wavelet, dados_test)
SE_wavelet <- calc_sq_error_events(predict(fit_wavelet, dados_test),
                                   dados_test$tempo,
                                   dados_test$cens)
brier_wavelet <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_wavelet, dados_test)),
  times_eval = times_eval
)

## Cauchy
mb_cauchy <- microbenchmark({
  fit_cauchy <- fastsvm(
    data=dados_train,
    time_col="tempo", delta_col="cens",
    kernel=function(x,z)
      my_cauchy(x,z,gamma=tuned_list$cauchy$best_params$kernel$gamma),
    alpha=tuned_list$cauchy$best_params$alpha,
    rank_ratio=0, fit_intercept=TRUE
  )
}, times = 1L)
time_cauchy <- mb_cauchy$time / 1e9

saveRDS(fit_cauchy, "aplicacao_viarapida/outputs/cauchy.RDS")

CI_cauchy <- score(fit_cauchy, dados_test)
SE_cauchy <- calc_sq_error_events(predict(fit_cauchy, dados_test),
                                  dados_test$tempo,
                                  dados_test$cens)
brier_cauchy <- brier(
  time = dados_test$tempo,
  cens = dados_test$cens,
  T_hat = as.numeric(predict(fit_cauchy, dados_test)),
  times_eval = times_eval
)

CI_individuais <- c(
  linear = CI_linear,
  poly = CI_poly,
  rbf = CI_rbf,
  laplacian = CI_laplacian,
  wavelet = CI_wavelet,
  cauchy = CI_cauchy
)

#########################################
### SRM                            ######
#########################################
# SRM no crop
mb_srm <- microbenchmark({
  srm <- safe_random_machines(
    data = dados_train,
    newdata = dados_test,
    time_col = "tempo",
    delta_col = "cens",
    kernels = final_kernels,
    crop = NULL,
    B = 100,
    cores = n_cores,
    seed = initial_seed,
    .progress = TRUE
  )
}, times = 1L)
time_srm <- mb_srm$time / 1e9

if (!is.null(srm$preds) &&
    length(srm$preds)==nrow(dados_test)) {
  CI_srm <- score(srm, dados_test)
  brier_srm <- brier(
    time = dados_test$tempo,
    cens = dados_test$cens,
    T_hat = srm$preds,
    times_eval = times_eval
  )
  SE_srm <- calc_sq_error_events(srm$preds, dados_test$tempo, dados_test$cens)
} else {
  CI_srm <- NA
  SE_srm <- NA
  brier_srm <- NA
  time_srm <- NA
}
saveRDS(srm, "aplicacao_viarapida/outputs/srm.RDS")

# SRM best kernel
melhor_kernel <- names(which.max(CI_individuais))
kernel_unico <- setNames(list(final_kernels[[melhor_kernel]]), melhor_kernel)

mb_srm_uni <- microbenchmark({
  srm_kernel_unico <- safe_random_machines(
    data = dados_train,
    newdata = dados_test,
    time_col = "tempo",
    delta_col = "cens",
    kernels = kernel_unico,
    B = 100,
    cores = n_cores,
    seed = initial_seed,
    .progress = TRUE,
    crop = NULL
  )
}, times = 1L)
time_srm_kernel_unico <- mb_srm_uni$time / 1e9

if (!is.null(srm_kernel_unico$preds) &&
    length(srm_kernel_unico$preds)==nrow(dados_test)) {
  CI_srm_kernel_unico <- score(srm_kernel_unico, dados_test)
  brier_srm_kernel_unico <- brier(
    time = dados_test$tempo,
    cens = dados_test$cens,
    T_hat = srm_kernel_unico$preds,
    times_eval = times_eval
  )
  SE_srm_kernel_unico <- calc_sq_error_events(srm_kernel_unico$preds, dados_test$tempo, dados_test$cens)
} else {
  CI_srm_kernel_unico <- NA
  SE_srm_kernel_unico <- NA
  brier_srm_kernel_unico <- NA
  time_srm_kernel_unico <- NA
}

saveRDS(srm_kernel_unico, "aplicacao_viarapida/outputs/srm_kernel_unico.RDS")

# SRM with mtry
mb_srm_mtry <- microbenchmark({
  srm_mtry <- safe_random_machines(
    data = dados_train,
    newdata = dados_test,
    time_col = "tempo",
    delta_col = "cens",
    kernels = final_kernels,
    B = 100,
    mtry = floor(sqrt(ncol(dados_train) - 2)),
    cores = n_cores,
    seed = initial_seed,
    .progress = TRUE,
    crop = NULL
  )
}, times = 1L)
time_srm_mtry <- mb_srm_mtry$time / 1e9

if (!is.null(srm_mtry$preds) && length(srm_mtry$preds) == nrow(dados_test)) {
  CI_srm_mtry <- score(srm_mtry, dados_test)
  brier_srm_mtry <- brier(
    time = dados_test$tempo,
    cens = dados_test$cens,
    T_hat = srm_mtry$preds,
    times_eval = times_eval
  )
  SE_srm_mtry <- calc_sq_error_events(
    srm_mtry$preds,
    dados_test$tempo,
    dados_test$cens
  )
} else {
  CI_srm_mtry <- NA
  SE_srm_mtry <- NA
  brier_srm_mtry <- NA
  time_srm_mtry <- NA
}

saveRDS(srm_mtry, "aplicacao_viarapida/outputs/srm_mtry.RDS")

# SRM with crop 0.2
mb_srm_crop_0.2 <- microbenchmark({
  srm_crop_0.2 <- safe_random_machines(
    data = dados_train,
    newdata = dados_test,
    time_col = "tempo",
    delta_col = "cens",
    kernels = final_kernels,
    B = 100,
    cores = n_cores,
    seed = initial_seed,
    .progress = TRUE,
    crop = 0.2
  )
}, times = 1L)
time_srm_crop_0.2 <- mb_srm_crop_0.2$time / 1e9

if (!is.null(srm_crop_0.2$preds) &&
    length(srm_crop_0.2$preds) == nrow(dados_test)) {
  CI_srm_crop_0.2 <- score(srm_crop_0.2, dados_test)
  brier_srm_crop_0.2 <- brier(
    time = dados_test$tempo,
    cens = dados_test$cens,
    T_hat = srm_crop_0.2$preds,
    times_eval = times_eval
  )
  SE_srm_crop_0.2 <- calc_sq_error_events(srm_crop_0.2$preds, dados_test$tempo, dados_test$cens)
} else {
  CI_srm_crop_0.2 <- NA
  SE_srm_crop_0.2 <- NA
  brier_srm_crop_0.2 <- NA
  time_srm_crop_0.2 <- NA
}

saveRDS(srm_crop_0.2, "aplicacao_viarapida/outputs/srm_crop_0.2.RDS")

# SRM with crop 0.3
mb_srm_crop_0.3 <- microbenchmark({
  srm_crop_0.3 <- safe_random_machines(
    data = dados_train,
    newdata = dados_test,
    time_col = "tempo",
    delta_col = "cens",
    kernels = final_kernels,
    B = 100,
    cores = n_cores,
    seed = initial_seed,
    .progress = TRUE,
    crop = 0.3
  )
}, times = 1L)
time_srm_crop_0.3 <- mb_srm_crop_0.3$time / 1e9

if (!is.null(srm_crop_0.3$preds) &&
    length(srm_crop_0.3$preds) == nrow(dados_test)) {
  CI_srm_crop_0.3 <- score(srm_crop_0.3, dados_test)
  brier_srm_crop_0.3 <- brier(
    time = dados_test$tempo,
    cens = dados_test$cens,
    T_hat = srm_crop_0.3$preds,
    times_eval = times_eval
  )
  SE_srm_crop_0.3 <- calc_sq_error_events(srm_crop_0.3$preds, dados_test$tempo, dados_test$cens)
} else {
  CI_srm_crop_0.3 <- NA
  SE_srm_crop_0.3 <- NA
  brier_srm_crop_0.3 <- NA
  time_srm_crop_0.3 <- NA
}

saveRDS(srm_crop_0.3, "aplicacao_viarapida/outputs/srm_crop_0.3.RDS")

results <- tibble(
  CI_srm = CI_srm,
  CI_srm_mtry = CI_srm_mtry,
  melhor_kernel = melhor_kernel,
  CI_srm_kernel_unico = CI_srm_kernel_unico,
  CI_srm_crop_0.3 = CI_srm_crop_0.3,
  CI_srm_crop_0.2 = CI_srm_crop_0.2,
  CI_linear = CI_linear,
  CI_poly = CI_poly,
  CI_rbf = CI_rbf,
  CI_laplacian = CI_laplacian,
  CI_wavelet = CI_wavelet,
  CI_cauchy = CI_cauchy,
  SE_srm = SE_srm,
  SE_srm_kernel_unico = SE_srm_kernel_unico,
  SE_srm_mtry = SE_srm_mtry,
  SE_srm_crop_0.3 = SE_srm_crop_0.3,
  SE_srm_crop_0.2 = SE_srm_crop_0.2,
  SE_linear = SE_linear,
  SE_poly = SE_poly,
  SE_rbf = SE_rbf,
  SE_laplacian = SE_laplacian,
  SE_wavelet = SE_wavelet,
  SE_cauchy = SE_cauchy,
  brier_srm = brier_srm$IBS,
  brier_srm_kernel_unico = brier_srm_kernel_unico$IBS,
  brier_srm_mtry = brier_srm_mtry$IBS,
  brier_srm_crop_0.3 = brier_srm_crop_0.3$IBS,
  brier_srm_crop_0.2 = brier_srm_crop_0.2$IBS,
  brier_linear = brier_linear$IBS,
  brier_poly = brier_poly$IBS,
  brier_rbf = brier_rbf$IBS,
  brier_laplacian = brier_laplacian$IBS,
  brier_wavelet = brier_wavelet$IBS,
  brier_cauchy = brier_cauchy$IBS,
  time_tuning = time_tuning,
  time_linear = time_linear,
  time_poly = time_poly,
  time_rbf = time_rbf,
  time_laplacian = time_laplacian,
  time_wavelet = time_wavelet,
  time_cauchy = time_cauchy,
  time_srm = time_srm,
  time_srm_kernel_unico = time_srm_kernel_unico,
  time_srm_mtry = time_srm_mtry,
  time_srm_crop_0.3 = time_srm_crop_0.3,
  time_srm_crop_0.2 = time_srm_crop_0.2
)

write_csv(results, "aplicacao_viarapida/outputs/metricas_aplicacao.csv")






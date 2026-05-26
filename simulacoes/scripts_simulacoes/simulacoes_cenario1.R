# Carregando pacotes necessários
if (!requireNamespace("FastSurvivalSVM", quietly = TRUE)) {
  remotes::install_github("prdm0/FastSurvivalSVM", upgrade = "never")
}

local_lib <- "~/R/libs"
dir.create(local_lib, showWarnings = FALSE, recursive = TRUE)
.libPaths(unique(c(local_lib, .libPaths())))

required_pkgs <- c(
  "readr","survival","caret","dplyr","purrr",
  "mirai","carrier","FastSurvivalSVM","microbenchmark"
)

invisible(lapply(required_pkgs, function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Pacote '%s' não instalado.", pkg))
  suppressPackageStartupMessages(
    library(pkg, character.only = TRUE, quietly = TRUE)
  )
}))

message(">> Pacotes carregados com sucesso.")


# Carregando código auxiliar
get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grep(file_arg, args)])
  if (length(path) == 0) return(normalizePath(getwd()))
  normalizePath(dirname(path))
}

SCRIPT_DIR <- get_script_dir()
BASE_DIR   <- normalizePath(file.path(SCRIPT_DIR, ".."), mustWork = TRUE)

source(file.path("srm_setup.R"))

Sys.setenv(
  OMP_NUM_THREADS="1",
  MKL_NUM_THREADS="1",
  OPENBLAS_NUM_THREADS="1",
  NUMEXPR_NUM_THREADS="1",
  VECLIB_MAXIMUM_THREADS="1"
)

# Parâmetros das simulações
n_sim        <- 1000
n_list       <- c(300, 700, 1000)
prop_list    <- c(0.3, 0.5, 0.7)
initial_seed <- 123
n_cores      <- parallel::detectCores()

OUT_DIR <- file.path(SCRIPT_DIR, "resultados_sim_cenario1")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)


# Kernels e Grids para tuning
message(">> Preparando kernels e grids...")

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


# Função para rodar uma simulação
run_one_sim <- function(sim, n, prop_cen) {
  
  message(sprintf("[Sim %d] Rodando n=%d | cens=%.2f", sim, n, prop_cen))
  
  tryCatch({
    
    set.seed(initial_seed + sim)
    
    dados <- data_generation_20cov(n, prop_cen)
    dados <- dados[is.finite(dados$tempo), ]
    
    idx <- caret::createDataPartition(dados$cens, p = 0.7, list = FALSE)
    dados_train <- dados[idx, ]
    dados_test  <- dados[-idx, ]
    
    times_eval <- as.numeric(
      quantile(
        dados_train$tempo,
        probs = seq(0.1, 0.9, by = 0.1),
        na.rm = TRUE
      )
    )
    times_eval <- times_eval[times_eval > 0 & times_eval < max(dados_test$tempo)]
    
    
    
    mb_tuning <- microbenchmark({
      tuned_list <- tune_random_machines(
        data = dados_train, cv = 3,
        kernel_mix = kernel_mix,
        param_grids = param_grids,
        time_col = "tempo",
        delta_col = "cens",
        cores = n_cores
      )
    }, times = 1L)
    time_tuning <- mb_tuning$time / 1e9
    
    final_kernels <- as_kernels(tuned_list, kernel_mix)
    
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
    
    CI_linear <- score(fit_linear, dados_test)
    brier_linear <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_linear, dados_test)),
      times_eval = times_eval
    )
    
    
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
    
    CI_poly <- score(fit_poly, dados_test)
    brier_poly <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_poly, dados_test)),
      times_eval = times_eval
    )
    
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
    
    CI_rbf <- score(fit_rbf, dados_test)
    brier_rbf <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_rbf, dados_test)),
      times_eval = times_eval
    )
    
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
    
    CI_laplacian <- score(fit_laplacian, dados_test)
    brier_laplacian <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_laplacian, dados_test)),
      times_eval = times_eval
    )
    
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
    
    CI_wavelet <- score(fit_wavelet, dados_test)
    brier_wavelet <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_wavelet, dados_test)),
      times_eval = times_eval
    )
    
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
    
    CI_cauchy <- score(fit_cauchy, dados_test)
    brier_cauchy <- brier(
      time = dados_test$tempo,
      cens = dados_test$cens,
      T_hat = as.numeric(predict(fit_cauchy, dados_test)),
      times_eval = times_eval
    )
    
    
    CI_individuais <- c(
      linear=CI_linear, poly=CI_poly, rbf=CI_rbf,
      laplacian=CI_laplacian, wavelet=CI_wavelet, cauchy=CI_cauchy
    )
    
    melhor_kernel <- names(which.max(CI_individuais))
    
    mb_srm <- microbenchmark({
      srm <- safe_random_machines(
        data=dados_train,
        newdata=dados_test,
        time_col="tempo",
        delta_col="cens",
        kernels=final_kernels,
        crop=NULL,
        B=100,
        cores=n_cores,
        seed=initial_seed+sim,
        .progress=FALSE
      )
    }, times = 1L)
    time_srm <- mb_srm$time / 1e9
    
    if (!is.null(srm$preds) && length(srm$preds)==nrow(dados_test)) {
      CI_srm <- score(srm, dados_test)
      brier_srm <- brier(
        time = dados_test$tempo,
        cens = dados_test$cens,
        T_hat = srm$preds,
        times_eval = times_eval
      )
    } else {
      CI_srm <- NA_real_
      brier_srm <- NA_real_
      time_srm <- NA_real_
    }
    
    kernel_unico <- setNames(list(final_kernels[[melhor_kernel]]), melhor_kernel)
    
    mb_srm_uni <- microbenchmark({
      srm_kernel_unico <- safe_random_machines(
        data=dados_train,
        newdata=dados_test,
        time_col="tempo",
        delta_col="cens",
        kernels=kernel_unico,
        B=100,
        cores=n_cores,
        seed=initial_seed+sim,
        .progress=FALSE,
        crop=NULL
      )
    }, times = 1L)
    time_srm_kernel_unico <- mb_srm_uni$time / 1e9
    
    if (!is.null(srm_kernel_unico$preds) && length(srm_kernel_unico$preds)==nrow(dados_test)) {
      CI_srm_kernel_unico <- score(srm_kernel_unico, dados_test)
      brier_srm_kernel_unico <- brier(
        time = dados_test$tempo,
        cens = dados_test$cens,
        T_hat = srm_kernel_unico$preds,
        times_eval = times_eval
      )
    } else {
      CI_srm_kernel_unico <- NA_real_
      brier_srm_kernel_unico <- NA_real_
      time_srm_kernel_unico <- NA_real_
    }
    
    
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
        seed = initial_seed + sim,
        .progress=FALSE,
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
    } else {
      CI_srm_mtry <- NA_real_
      brier_srm_mtry <- NA_real_
      time_srm_mtry <- NA_real_
    }
    
    mb_srm_crop_0.2 <- microbenchmark({
      srm_crop_0.2 <- safe_random_machines(
        data = dados_train,
        newdata = dados_test,
        time_col = "tempo",
        delta_col = "cens",
        kernels = final_kernels,
        B = 100,
        cores = n_cores,
        seed = initial_seed + sim,
        .progress=FALSE,
        crop = 0.2
      )
    }, times = 1L)
    time_srm_crop_0.2 <- mb_srm_crop_0.2$time / 1e9
    
    if (!is.null(srm_crop_0.2$preds) && length(srm_crop_0.2$preds) == nrow(dados_test)) {
      CI_srm_crop_0.2 <- score(srm_crop_0.2, dados_test)
      brier_srm_crop_0.2 <- brier(
        time = dados_test$tempo,
        cens = dados_test$cens,
        T_hat = srm_crop_0.2$preds,
        times_eval = times_eval
      )
    } else {
      CI_srm_crop_0.2 <- NA_real_
      brier_srm_crop_0.2 <- NA_real_
      time_srm_crop_0.2 <- NA_real_
    }
    
    mb_srm_crop_0.3 <- microbenchmark({
      srm_crop_0.3 <- safe_random_machines(
        data = dados_train,
        newdata = dados_test,
        time_col = "tempo",
        delta_col = "cens",
        kernels = final_kernels,
        B = 100,
        cores = n_cores,
        seed = initial_seed + sim,
        .progress=FALSE,
        crop = 0.3
      )
    }, times = 1L)
    time_srm_crop_0.3 <- mb_srm_crop_0.3$time / 1e9
    
    if (!is.null(srm_crop_0.3$preds) && length(srm_crop_0.3$preds) == nrow(dados_test)) {
      CI_srm_crop_0.3 <- score(srm_crop_0.3, dados_test)
      brier_srm_crop_0.3 <- brier(
        time = dados_test$tempo,
        cens = dados_test$cens,
        T_hat = srm_crop_0.3$preds,
        times_eval = times_eval
      )
    } else {
      CI_srm_crop_0.3 <- NA_real_
      brier_srm_crop_0.3 <- NA_real_
      time_srm_crop_0.3 <- NA_real_
    }
    
    
    out <- tibble(
      sim = sim,
      n = n,
      seed = initial_seed + sim,
      prop_cens = prop_cen,
      
      CI_srm_crop_0.3 = CI_srm_crop_0.3,
      CI_srm_crop_0.2 = CI_srm_crop_0.2,
      CI_srm = CI_srm,
      CI_srm_mtry = CI_srm_mtry,
      CI_srm_kernel_unico = CI_srm_kernel_unico,
      melhor_kernel = melhor_kernel,
      
      CI_linear = CI_linear,
      CI_poly = CI_poly,
      CI_rbf = CI_rbf,
      CI_laplacian = CI_laplacian,
      CI_wavelet = CI_wavelet,
      CI_cauchy = CI_cauchy,
      
      # ---- IBS ----
      brier_srm_crop_0.2 =
        if (!is.list(brier_srm_crop_0.2)) NA_real_
      else brier_srm_crop_0.2$IBS,
      
      brier_srm_crop_0.3 =
        if (!is.list(brier_srm_crop_0.3)) NA_real_
      else brier_srm_crop_0.3$IBS,
      
      brier_srm =
        if (!is.list(brier_srm)) NA_real_
      else brier_srm$IBS,
      
      brier_srm_mtry =
        if (!is.list(brier_srm_mtry)) NA_real_
      else brier_srm_mtry$IBS,
      
      brier_srm_kernel_unico =
        if (!is.list(brier_srm_kernel_unico)) NA_real_
      else brier_srm_kernel_unico$IBS,
      
      brier_linear = brier_linear$IBS,
      brier_poly = brier_poly$IBS,
      brier_rbf = brier_rbf$IBS,
      brier_laplacian = brier_laplacian$IBS,
      brier_wavelet = brier_wavelet$IBS,
      brier_cauchy = brier_cauchy$IBS,
      
      # ---- tempos de execução ----
      time_tuning = time_tuning,
      time_srm_crop_0.2 = time_srm_crop_0.2,
      time_srm_crop_0.3 = time_srm_crop_0.3,
      time_srm_kernel_unico = time_srm_kernel_unico,
      time_srm = time_srm,
      time_srm_mtry = time_srm_mtry,
      time_linear = time_linear,
      time_poly = time_poly,
      time_rbf = time_rbf,
      time_laplacian = time_laplacian,
      time_wavelet = time_wavelet,
      time_cauchy = time_cauchy
    )
    
    # limpeza para reticulate a cada simulação
    try(reticulate::py_run_string("import gc; gc.collect()"), silent = TRUE)
    gc()
    
    # reset pesado periódico 
    if (sim %% 10 == 0) {   
      try(reticulate::py_finalize(), silent = TRUE)
      try(reticulate::py_initialize(), silent = TRUE)
    }
    
    
    out
    
  }, error = \(e) {
    
    tibble(sim = sim, n = n, prop_cens = prop_cen, error = as.character(e))
  })
}

# Loop de simulações

get_last_sim <- function(file_out) {
  if (!file.exists(file_out)) return(0L)
  x <- tryCatch(
    readr::read_csv(file_out, col_types = readr::cols_only(sim = readr::col_integer())),
    error = function(e) NULL
  )
  if (is.null(x) || nrow(x) == 0) return(0L)
  max(x$sim, na.rm = TRUE)
}

for (n in n_list) {
  for (prop_cen in prop_list) {
    
    file_out <- file.path(OUT_DIR, sprintf("result_n%d_prop%.2f.csv", n, prop_cen))
    
    last_sim <- get_last_sim(file_out)
    if (last_sim >= n_sim) {
      message(sprintf(">> PULADO n=%d | cens=%.2f — já tem %d sims.", n, prop_cen, last_sim))
      next
    }
    
    message(sprintf(">> Rodando n=%d | cens=%.2f (sim %d..%d)", n, prop_cen, last_sim+1L, n_sim))
    
    for (sim in seq.int(last_sim + 1L, n_sim)) {
      res <- run_one_sim(sim, n, prop_cen)
      readr::write_csv(res, file_out, append = file.exists(file_out))
      if (sim %% 10 == 0) message(sprintf(">> progresso: %d/%d", sim, n_sim))
    }
  }
}


message("\n>> TODAS AS SIMULAÇÕES FINALIZADAS <<\n")

# Agregando resultados

arquivos <- list.files(
  OUT_DIR,
  pattern = "^result_n\\d+_prop[0-9.]+\\.csv$",
  full.names = TRUE
)

todas <- arquivos %>%
  purrr::map_dfr(readr::read_csv)

readr::write_csv(
  todas,
  file.path(OUT_DIR, "todas_simulacoes_cenario1.csv")
)

cat(
  "\n\n>> ARQUIVO FINAL GERADO EM: ",
  file.path(OUT_DIR, "todas_simulacoes_cenario1.csv"),
  "\n"
)

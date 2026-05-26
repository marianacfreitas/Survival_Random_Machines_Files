### Loading libraries -------------------------------
library(purrr)
library(mirai)
library(dplyr)

### Creating kernel functions -----------------------

# Wavelet
my_wavelet <- function(x, z, A, alpha, gamma) {
  x <- as.numeric(x)
  z <- as.numeric(z)
  
  u <- (x - z) / A
  
  prod(cos(alpha * u) * exp(-gamma * u^2))
}

# Cauchy
my_cauchy <- function(x, z, gamma) {
  d2 <- sum((as.numeric(x) - as.numeric(z))^2)
  1 / (1 + gamma * d2)
}

empirical_survival <- function(T_hat_train, time, cens, t, T_hat_i) {
  
  idx <- which(T_hat_train >= T_hat_i)
  if (length(idx) == 0) return(0)
  
  mean(time[idx] > t)
}


brier <- function(time, cens, T_hat, times_eval) {
  
  n <- length(time)
  
  # são usados apenas os tempos de avaliação entre o menor e  aior tempos de ocorrência do evento
  times_eval <- unique(times_eval)
  times_eval <- times_eval[
    times_eval > min(time[cens == 1]) &
      times_eval < max(time)
  ]
  
  if (length(times_eval) < 2) {
    return(list(brier_by_time = NA_real_, IBS = NA_real_))
  }
  
  # estimativa da sobrevivência da censura (KM)
  kmG <- survival::survfit(
    survival::Surv(time, cens == 0) ~ 1
  )
  
  G_hat <- stats::stepfun(
    kmG$time,
    c(1, kmG$surv)
  )
  
  brier_at_t <- function(t) {
    
    y <- as.numeric(time > t)
    
    # sobrevivência empírica condicionada ao T_hat
    S_hat <- sapply(T_hat, function(T_i) {
      empirical_survival(T_hat, time, cens, t, T_i)
    })
    
    w <- numeric(n)
    
    idx_event <- (time <= t & cens == 1)
    w[idx_event] <- 1 / G_hat(time[idx_event])
    
    idx_surv <- (time > t)
    w[idx_surv] <- 1 / G_hat(t)
    
    w[!is.finite(w)] <- 0
    
    sum(w * (y - S_hat)^2) / n
  }
  
  brier_t <- sapply(times_eval, brier_at_t)
  
  IBS <- pracma::trapz(times_eval, brier_t) /
    (max(times_eval) - min(times_eval))
  
  list(
    brier_by_time = brier_t,
    IBS = IBS
  )
}

# Cálculo MSE
calc_sq_error_events <- function(t_hat, t, status) {
  # Filtra apenas status = 1
  idx_event <- which(status == 1)
  
  # Tempos observados e preditos somente para eventos
  t_hat_event <- t_hat[idx_event]
  t_event <- t[idx_event]
  
  # Soma dos erros quadráticos
  sum((t_hat_event - t_event)^2)/length(idx_event)
}


 





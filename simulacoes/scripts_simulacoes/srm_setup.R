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


### Gerar dados com 20 covariáveis -----------------------
data_generation_20cov <- function(n, prop_cen) {
  x1  <- rnorm(n, 1, 1)
  x2  <- rnorm(n, 2, 2)
  x3  <- rexp(n)
  x4  <- rnorm(n)
  x5  <- runif(n, -1, 1)
  x6  <- rbinom(n, 1, 0.5)
  x7  <- rpois(n, 2)
  x8  <- rchisq(n, 3)
  x9  <- rnorm(n, 0, 3)
  x10 <- rexp(n, rate = 2)
  x11 <- rnorm(n)
  x12 <- runif(n, 0, 2)
  x13 <- rnorm(n, -1, 1)
  x14 <- rpois(n, 1)
  x15 <- rgamma(n, shape = 2)
  x16 <- rnorm(n, 0, 0.5)
  x17 <- runif(n, -2, 2)
  x18 <- rchisq(n, 1)
  x19 <- rnorm(n, 1, 2)
  x20 <- rgamma(n, shape = 1.5)
  
  xbeta <- 0.4*x1 +
    0.3*log(abs(x2)+1) +
    0.5*sin(x3) +
    0.2*x4*x5 +
    0.3*(x6) +
    0.1*x7 +
    0.05*x8 +
    0.2*cos(x9) +
    0.1*sqrt(x10 + 1) +
    0.3*x11 +
    0.2*(x12^2) +
    0.1*x13*x14 +
    0.15*log(x15 + 1) +
    0.25*x16 +
    0.3*sin(x17) +
    0.05*x18 +
    0.2*x19 +
    0.1*(x20^0.5)
  
  # parâmetros da Weibull
  shape <- 2
  scale <- 5
  
  u <- runif(n, 0, 1)
  time_t <- ((-log(1 - u))^(1 / shape)) * scale * exp(-xbeta)
  
  ind_cens <- sample(1:n, n * prop_cen, replace = FALSE)
  time_gerado <- time_t
  time_gerado[ind_cens] <- runif(length(ind_cens), min(time_t), time_t[ind_cens])
  
  cens <- rep(1, n)
  cens[ind_cens] <- 0
  
  dados_g <- data.frame(
    tempo = time_gerado,
    cens = cens,
    x1, x2, x3, x4, x5, x6, x7, x8, x9, x10,
    x11, x12, x13, x14, x15, x16, x17, x18, x19, x20
  )
  
  return(dados_g)
}


### Métrica para quadrado dos erros ----------------------------

calc_sq_error_events <- function(t_hat, t, status) {
  # Filtra apenas status = 1
  idx_event <- which(status == 1)
  
  # Tempos observados e preditos somente para eventos
  t_hat_event <- t_hat[idx_event]
  t_event <- t[idx_event]
  
  # Soma dos erros quadráticos
  sum((t_hat_event - t_event)^2)/length(idx_event)
}






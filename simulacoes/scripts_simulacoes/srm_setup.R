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


### Gerar dados com 30 covariáveis -----------------------
data_generation30 <- function(n, prop_cen,
                              rho_ar  = 0.6,
                              rho_cs  = 0.4,
                              rho_blk = 0.7,
                              df_t    = 4,
                              seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # helpers ------------------------------------------------
  AR1 <- function(p, rho) rho ^ abs(outer(1:p, 1:p, "-"))
  CS  <- function(p, rho) { M <- matrix(rho, p, p); diag(M) <- 1; M }
  BLK <- function(p, k, rho) { # k = tamanhos dos blocos (somam p)
    M <- diag(p)
    idx <- 0
    for (b in k) {
      ind <- (idx + 1):(idx + b)
      M[ind, ind] <- CS(b, rho)
      idx <- idx + b
    }
    M
  }
  
  # BLOCO 1: AR(1) (dependência por "proximidade" de índice)
  # x1..x10
  p1 <- 10
  Sigma1 <- AR1(p1, rho_ar)
  
  # BLOCO 2: Compound symmetry / equicorrelação (todo mundo parecido)
  # x11..x15
  p2 <- 5
  Sigma2 <- CS(p2, rho_cs)
  
  # BLOCO 3: Blocos equicorrelacionados (clusters)
  # x16..x23 (3 blocos: 3,3,2)
  p3 <- 8
  Sigma3 <- BLK(p3, k = c(3,3,2), rho = rho_blk)
  
  # BLOCO 4: Dependência por fatores latentes (correlação induzida por "drivers" comuns)
  # x24..x30 (fator 2D + ruído)
  p4 <- 7
  L <- matrix(c(
    0.9, 0.1,
    0.8, 0.2,
    0.7, 0.3,
    0.6, 0.4,
    0.5, 0.5,
    0.4, 0.6,
    0.3, 0.7
  ), nrow = p4, byrow = TRUE)
  Psi <- diag(rep(0.35, p4))  # unicidade (quanto menor, mais correlação)
  Sigma4 <- L %*% t(L) + Psi
  # normaliza para diag=1
  D4 <- diag(1 / sqrt(diag(Sigma4)))
  Sigma4 <- D4 %*% Sigma4 %*% D4
  
  # Gerando dependência "mais pesada" via t-copula (caudas pesadas)
  # Usamos t multivariado: Z = G / sqrt(W/df), com W ~ chi^2_df
  library(MASS)
  
  Z1 <- MASS::mvrnorm(n, mu = rep(0, p1), Sigma = Sigma1)
  Z2 <- MASS::mvrnorm(n, mu = rep(0, p2), Sigma = Sigma2)
  Z3 <- MASS::mvrnorm(n, mu = rep(0, p3), Sigma = Sigma3)
  Z4 <- MASS::mvrnorm(n, mu = rep(0, p4), Sigma = Sigma4)
  
  Z  <- cbind(Z1, Z2, Z3, Z4)  # n x 30
  W  <- rchisq(n, df = df_t)
  Zt <- Z / sqrt(W / df_t)     # t-copula latente (dependência com caudas)
  
  U <- pt(Zt, df = df_t)       # Uniform(0,1) preservando dependência (copula t)
  
  # Transformando marginais (mistura de tipos)
  # x1..x30
  x1  <- qnorm(U[,1],  1, 1)
  x2  <- qnorm(U[,2],  2, 2)
  x3  <- qexp (U[,3],  rate = 1)
  x4  <- qnorm(U[,4],  0, 1)
  x5  <- qunif(U[,5], -1, 1)
  x6  <- as.integer(U[,6] < 0.5)
  x7  <- qpois(U[,7], lambda = 2)
  x8  <- qchisq(U[,8], df = 3)
  x9  <- qnorm(U[,9],  0, 3)
  x10 <- qexp (U[,10], rate = 2)
  
  x11 <- qnorm(U[,11], 0, 1)
  x12 <- qunif(U[,12], 0, 2)
  x13 <- qnorm(U[,13], -1, 1)
  x14 <- qpois(U[,14], lambda = 1)
  x15 <- qgamma(U[,15], shape = 2, rate = 1)
  
  x16 <- qnorm(U[,16], 0, 0.5)
  x17 <- qunif(U[,17], -2, 2)
  x18 <- qchisq(U[,18], df = 1)
  x19 <- qnorm(U[,19], 1, 2)
  x20 <- qgamma(U[,20], shape = 1.5, rate = 1)
  x21 <- as.integer(U[,21] < 0.35)        # Bernoulli com p diferente
  x22 <- qpois(U[,22], lambda = 4)
  x23 <- qexp (U[,23], rate = 0.7)
  
  # BLOCO “fatores”: deixo algumas contínuas com não linearidade explícita
  z24 <- qnorm(U[,24])
  z25 <- qnorm(U[,25])
  z26 <- qnorm(U[,26])
  z27 <- qnorm(U[,27])
  z28 <- qnorm(U[,28])
  z29 <- qnorm(U[,29])
  z30 <- qnorm(U[,30])
  
  # não linear + heterocedasticidade induzida (dependência diferente)
  x24 <- z24
  x25 <- z25
  x26 <- z26 * exp(0.25*z24)              # variância depende de outra covariável
  x27 <- sin(z27) + 0.2*z25               # relação não linear (monótona não)
  x28 <- (z28^2)                          # fortemente assimétrica, dependente
  x29 <- as.integer(plogis(1.2*z24 - 0.8*z25) > runif(n))  # binária correlacionada de forma logística
  x30 <- qgamma(pnorm(0.6*z24 + 0.4*z30), shape = 3, rate = 1)  # gamma correlacionada via score
  
  # Seu xbeta (ajuste p/ 30 vars) — exemplo com mistura
  xbeta <- 0.35*x1 +
    0.25*log(abs(x2)+1) +
    0.45*sin(x3) +
    0.18*x4*x5 +
    0.22*x6 +
    0.08*x7 +
    0.04*x8 +
    0.18*cos(x9) +
    0.10*sqrt(x10 + 1) +
    0.22*x11 +
    0.16*(x12^2) +
    0.08*x13*x14 +
    0.12*log(x15 + 1) +
    0.20*x16 +
    0.24*sin(x17) +
    0.05*x18 +
    0.16*x19 +
    0.08*sqrt(x20 + 0.1) +
    0.15*x21 +
    0.05*log(x22 + 1) +
    0.10*x23 +
    0.18*x24 +
    0.12*x25 +
    0.08*x26 +
    0.10*x27 +
    0.05*x28 +
    0.12*x29 +
    0.06*log(x30 + 1)
  
  # Weibull baseline
  shape <- 2
  scale <- 5
  u <- runif(n)
  time_t <- ((-log(1 - u))^(1 / shape)) * scale * exp(-xbeta)
  
  # Censura por fração (como no teu código)
  ind_cens <- sample.int(n, size = floor(n * prop_cen), replace = FALSE)
  time_obs <- time_t
  time_obs[ind_cens] <- runif(length(ind_cens), min(time_t), time_t[ind_cens])
  
  cens <- rep(1, n); cens[ind_cens] <- 0
  
  data.frame(
    tempo = time_obs, cens = cens,
    x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,
    x11,x12,x13,x14,x15,x16,x17,x18,x19,x20,
    x21,x22,x23,x24,x25,x26,x27,x28,x29,x30
  )
}


data_generation30_AR1 <- function(n, prop_cen, rho = 0.6, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  # AR(1) correlation matrix
  AR1 <- function(p, rho) rho ^ abs(outer(1:p, 1:p, "-"))
  
  # latent Gaussian copula with AR(1)
  library(MASS)
  p <- 30
  Sigma <- AR1(p, rho)
  Z <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  U <- pnorm(Z)  # uniforms preserving AR(1) dependence
  
  x1  <- qnorm(U[,1],  1, 1)
  x2  <- qnorm(U[,2],  2, 2)
  x3  <- qexp (U[,3],  rate = 1)
  x4  <- qnorm(U[,4],  0, 1)
  x5  <- qunif(U[,5], -1, 1)
  x6  <- as.integer(U[,6] < 0.5)
  x7  <- qpois(U[,7], lambda = 2)
  x8  <- qchisq(U[,8], df = 3)
  x9  <- qnorm(U[,9],  0, 3)
  x10 <- qexp (U[,10], rate = 2)
  
  x11 <- qnorm(U[,11], 0, 1)
  x12 <- qunif(U[,12], 0, 2)
  x13 <- qnorm(U[,13], -1, 1)
  x14 <- qpois(U[,14], lambda = 1)
  x15 <- qgamma(U[,15], shape = 2, rate = 1)
  
  x16 <- qnorm(U[,16], 0, 0.5)
  x17 <- qunif(U[,17], -2, 2)
  x18 <- qchisq(U[,18], df = 1)
  x19 <- qnorm(U[,19], 1, 2)
  x20 <- qgamma(U[,20], shape = 1.5, rate = 1)
  
  x21 <- qnorm(U[,21], 0, 1)
  x22 <- qexp (U[,22], rate = 0.8)
  x23 <- qunif(U[,23], -3, 3)
  x24 <- qpois(U[,24], lambda = 3)
  x25 <- as.integer(U[,25] < 0.35)
  
  x26 <- qgamma(U[,26], shape = 3, rate = 1)
  x27 <- qchisq(U[,27], df = 2)
  x28 <- qnorm(U[,28], 0, 2)
  x29 <- qexp (U[,29], rate = 1.5)
  x30 <- qunif(U[,30], 0, 5)
  
  xbeta <- 0.35*x1 +
    0.25*log(abs(x2) + 1) +
    0.45*sin(x3) +
    0.18*x4*x5 +
    0.22*x6 +
    0.08*x7 +
    0.04*x8 +
    0.18*cos(x9) +
    0.10*sqrt(x10 + 1) +
    0.22*x11 +
    0.16*(x12^2) +
    0.08*x13*x14 +
    0.12*log(x15 + 1) +
    0.20*x16 +
    0.24*sin(x17) +
    0.05*x18 +
    0.16*x19 +
    0.08*sqrt(x20 + 0.1) +
    0.10*x21 +
    0.08*log(x22 + 1) +
    0.06*x23 +
    0.05*log(x24 + 1) +
    0.12*x25 +
    0.06*log(x26 + 1) +
    0.05*x27 +
    0.10*cos(x28) +
    0.06*sqrt(x29 + 1) +
    0.05*(x30^0.5)
  
  shape <- 2
  scale <- 5
  u <- runif(n)
  time_t <- ((-log(1 - u))^(1 / shape)) * scale * exp(-xbeta)
  
  # censoring by fixed proportion (like your code) ---------------------------
  ind_cens <- sample.int(n, size = floor(n * prop_cen), replace = FALSE)
  time_obs <- time_t
  time_obs[ind_cens] <- runif(length(ind_cens), min(time_t), time_t[ind_cens])
  
  cens <- rep(1, n)
  cens[ind_cens] <- 0
  
  data.frame(
    tempo = time_obs, cens = cens,
    x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,
    x11,x12,x13,x14,x15,x16,x17,x18,x19,x20,
    x21,x22,x23,x24,x25,x26,x27,x28,x29,x30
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


### Gerar dados com 3 covariáveis -----------------------
data_generation_3cov <- function(n, prop_cen) {
  # 3 covariaveis
  x1 <- rnorm(n, 1, 1)
  x2 <- rnorm(n, 2, 2)
  x3 <- rexp(n)
  # parâmetros da Weibull
  xbeta <- x1*log(abs(x2))+2*sin(x3-x2)^2
  shape <- 2
  scale <- 5
  # tempos verdadeiros (sem censura)
  u <- runif(n, 0, 1)
  time_t  <- ((-log(1- u))^(1/shape))*scale*exp(-xbeta)
  # selecionar quem será censurado e gerar os tempos
  ind_cens <- sample(1:n, n*prop_cen, replace = FALSE) 
  time_gerado <- time_t
  time_gerado[ind_cens] <- runif(length(ind_cens), min(time_t), time_t[ind_cens])
  # criando a indicadora de falha
  cens <- rep(1, n)
  cens[ind_cens] <- 0
  
  dados_g <- data.frame(tempo = time_gerado, cens = cens, 
                        x1 = x1, x2 = x2, x3 = x3)
  return(dados_g)
}

data_generation_genomics <- function(n = 100, p = 300,
                                     prop_cen = 0.4,
                                     rho = 0.7,
                                     s = 20,
                                     shape = 1.7,
                                     scale = 3.5,
                                     seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  stopifnot(p >= s)
  
  AR1 <- function(p, rho) rho ^ abs(outer(1:p, 1:p, "-"))
  Sigma <- AR1(p, rho)
  
  library(MASS)
  X <- MASS::mvrnorm(n, mu = rep(0, p), Sigma = Sigma)
  
  row_scale <- exp(rnorm(n, mean = 0, sd = 0.15))
  X <- X * row_scale
  
  colnames(X) <- paste0("g", 1:p)
  
  A <- 1:s
  g <- X[, A, drop = FALSE]
  
  eta <- 0.8 * sin(g[, 1]) +
    0.6 * (g[, 2]^2 - 1) +                 
    0.7 * log(abs(g[, 3]) + 1) +
    0.5 * (g[, 4] * g[, 5]) +              
    0.6 * cos(g[, 6]) +
    0.4 * (g[, 7] > 0) +                   
    0.5 * tanh(g[, 8]) +
    0.3 * (g[, 9] * (g[,10]^2 - 1)) +      
    0.4 * sin(g[,11] + g[,12]) +
    0.25 * (g[,13] * g[,14]) +
    0.35 * (g[,15]^3) / 3                  
  
  if (s > 15) {
    weak <- rowSums(g[, 16:s, drop = FALSE]) / sqrt(s - 15)
    eta <- eta + 0.25 * weak
  }
  
  
  u <- runif(n)
  T_true <- ((-log(u))^(1 / shape)) * scale * exp(-eta)
  
  ind_cens <- sample.int(n, size = floor(n * prop_cen), replace = FALSE)
  T_obs <- T_true
  # censor times uniformly between min(T_true) and T_true for censored individuals
  T_obs[ind_cens] <- runif(length(ind_cens), min(T_true), T_true[ind_cens])
  
  cens <- rep(1, n)
  cens[ind_cens] <- 0
  
  # Return as data.frame (tempo, cens, covariates)
  out <- data.frame(tempo = T_obs, cens = cens, X, check.names = FALSE)
  
  # Attach some metadata (useful in simulations)
  attr(out, "active_genes") <- paste0("g", A)
  attr(out, "rho") <- rho
  attr(out, "shape") <- shape
  attr(out, "scale") <- scale
  out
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






library(survival)
library(dplyr)
library(purrr)
library(readr)

df <- readxl::read_excel("aplicacao_viarapida/viarapida.xlsm", sheet = 1, col_names = TRUE) |>
 janitor::clean_names()

# Porcentagem de censura
perc_censored <- round(mean(df$delta == 0) * 100, 2)
perc_censored
n_censored <- sum(df$delta == 0)
n_censored

# Mediana de sobrevivência
fit <- survfit(Surv(tcc, delta) ~ 1, data = df)

median_surv <- summary(fit)$table["median"]
median_ci    <- summary(fit)$table[c("0.95LCL", "0.95UCL")]
median_surv
median_ci

# Survival at 1, 3 and 5 years

s <- summary(fit, times = c(3, 5, 7))
tibble(
  time = c(3, 5, 7),
  survival = round(s$surv, 2),
  lower = round(s$lower, 2),
  upper = round(s$upper, 2)
)

# Frequência para variáveis categóricas


vars <- setdiff(names(df), c("tcc", "delta"))

freq_tables <- map(vars, function(v) {
  tab <- df |>
    count(.data[[v]]) %>%
    mutate(prop = n / sum(n))
  
  list(variable = v, table = tab)
})

# Imprimir tabelas
walk(freq_tables, function(x) {
  cat("\nVariable:", x$variable, "\n")
  print(x$table)
})

if (!requireNamespace("processx", quietly = TRUE)) {
  install.packages("processx", repos = "https://cloud.r-project.org")
}

library(processx)

script <- normalizePath("simulacoes_cenario1.R", mustWork = TRUE)
script_dir <- dirname(script)
log_file <- file.path(script_dir, "cenario1.log")

max_restarts <- 100
wait_seconds <- 10

log_msg <- function(...) {
  msg <- sprintf("[%s] %s\n", Sys.time(), paste(..., collapse = " "))
  cat(msg)
  cat(msg, file = log_file, append = TRUE)
}

for (i in seq_len(max_restarts)) {
  log_msg("Tentativa", i, "iniciando", basename(script), "em", script_dir)
  
  px <- process$new(
    "Rscript",
    args = c(basename(script)),
    wd = script_dir,
    stdout = "|",
    stderr = "|",
    supervise = TRUE
  )
  
  repeat {
    px$poll_io(1000)
    
    out <- px$read_output_lines()
    if (length(out) > 0) {
      txt <- paste0(out, collapse = "\n")
      cat(txt, "\n")
      cat(txt, "\n", file = log_file, append = TRUE)
    }
    
    err <- px$read_error_lines()
    if (length(err) > 0) {
      txt <- paste0(err, collapse = "\n")
      cat(txt, "\n")
      cat(txt, "\n", file = log_file, append = TRUE)
    }
    
    if (!px$is_alive()) break
  }
  
  exit_code <- px$get_exit_status()
  
  if (identical(exit_code, 0L)) {
    log_msg("Script finalizou com sucesso.")
    quit(status = 0)
  }
  
  log_msg(
    "Script falhou com exit code", exit_code,
    "- reiniciando em", wait_seconds, "segundos..."
  )
  Sys.sleep(wait_seconds)
}

log_msg("Número máximo de tentativas atingido.")
quit(status = 1)
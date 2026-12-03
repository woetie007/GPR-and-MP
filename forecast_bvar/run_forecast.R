#!/usr/bin/env Rscript
###############################################################################
# run_forecast.R
# Recursive (expanding-window) inflation forecasts with a standard BVAR(12)
#
# Variables : industrial production, HICP, oil prices, policy rate
# Specs     : {levels, first differences} for IP and HICP
#           x {EONIA/EUR-STR 3M, EONIA/EUR-STR 3M adjusted with shadow rates}
#             Oil prices: log level x 100 (as in the thesis VARs)
#             Policy rate: always in levels
# Prior     : Minnesota, tightness 0.2, lag decay 1, own-lag prior mean 0.9
#             for level variables and 0 for differenced ones
# Forecasts : first forecast month 2019:M03 (estimation sample ends 2019:M02),
#             the sample expands by one month per origin up to 2025:M12,
#             horizon 360 months, full predictive density per origin
#
# Usage (from the project folder):
#   Rscript forecast_bvar/run_forecast.R
#   Rscript forecast_bvar/run_forecast.R --quick           # few draws, few origins
#   Rscript forecast_bvar/run_forecast.R --cores=8 --horizon=360 --start=2019-03
#
# Output: forecast_bvar/results/ (tables .tex, figures .png/.pdf, data .csv/.rds)
###############################################################################

args <- commandArgs(trailingOnly = TRUE)
get_flag  <- function(flag) any(args == flag)
get_value <- function(key, default) {
  hit <- grep(paste0("^", key, "="), args, value = TRUE)
  if (length(hit)) sub(paste0("^", key, "="), "", hit[1]) else default
}

FC_DIR <- local({
  f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(f)) return(normalizePath(dirname(sub("^--file=", "", f[1]))))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of)) return(normalizePath(dirname(of)))
  }
  if (file.exists("bvar_forecast_functions.R")) return(getwd())
  file.path(getwd(), "forecast_bvar")
})
PROJECT_DIR <- dirname(FC_DIR)

# UTF-8 locale (labels contain the euro sign)
if (!isTRUE(l10n_info()$`UTF-8`) && .Platform$OS.type != "windows") {
  for (loc in c("C.UTF-8", "C.utf8", "en_US.UTF-8")) {
    if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break
  }
}

#==========================================
# Configuration
#==========================================
QUICK        <- get_flag("--quick")
REPORT_ONLY  <- get_flag("--report-only")   # rebuild tables/figures from saved forecasts
LAGS         <- as.integer(get_value("--lags", "12"))
LAMBDA1      <- as.numeric(get_value("--lambda1", "0.2"))   # overall tightness
LAMBDA3      <- as.numeric(get_value("--lambda3", "1"))     # lag decay
MEAN_LEVELS  <- as.numeric(get_value("--prior-mean-levels", "0.9"))
HORIZON      <- as.integer(get_value("--horizon", "360"))
FIRST_TARGET <- as.Date(paste0(get_value("--start", "2019-03"), "-01"))
LAST_DATA    <- as.Date("2025-12-01")
BURNIN       <- as.integer(get_value("--burnin", if (QUICK) "200" else "4000"))
NDRAWS       <- as.integer(get_value("--ndraws", if (QUICK) "200" else "4000"))
THIN         <- as.integer(get_value("--thin", if (QUICK) "1" else "4"))
SEED         <- as.integer(get_value("--seed", "20190301"))
MIN_STABLE   <- as.integer(get_value("--min-stable", "100"))  # min. non-explosive draws for the stable variant
N_CORES      <- as.integer(get_value("--cores", max(1, min(8, parallel::detectCores() - 1))))
FIG_FORMATS  <- strsplit(get_value("--formats", "png,pdf"), ",")[[1]]
EVAL_H       <- c(1, 3, 6, 12, 24, 36)

#==========================================
# Packages and helpers
#==========================================
pkgs <- c("dplyr", "tidyr", "readr", "ggplot2", "knitr", "kableExtra")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) {
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(knitr); library(kableExtra)
})
source(file.path(FC_DIR, "bvar_forecast_functions.R"), encoding = "UTF-8")

OUT <- file.path(FC_DIR, "results")
dirs <- list(tables = file.path(OUT, "tables"), figures = file.path(OUT, "figures"),
             data = file.path(OUT, "data"), logs = file.path(OUT, "logs"))
invisible(lapply(dirs[c("data", "logs")], dir.create, recursive = TRUE, showWarnings = FALSE))

save_tex <- function(x, name) {
  writeLines(as.character(x), file.path(dirs$tables, paste0(name, ".tex")), useBytes = TRUE)
  message("  wrote ", basename(dirname(dirs$tables)), "/tables/", name, ".tex")
}
save_plot <- function(p, name, width, height) {
  for (fmt in FIG_FORMATS) {
    path <- file.path(dirs$figures, paste0(name, ".", fmt))
    if (fmt == "pdf") ggsave(path, p, width = width, height = height, device = cairo_pdf)
    else ggsave(path, p, width = width, height = height, dpi = 300)
  }
  message("  wrote ", basename(dirname(dirs$figures)), "/figures/", name)
}
tex_escape <- function(x) gsub("([%&_#$])", "\\\\\\1", x)

#==========================================
# Data
#==========================================
data <- read_csv(file.path(PROJECT_DIR, "data_thesis_r0838656.csv"),
                 show_col_types = FALSE, guess_max = 10000) %>%
  mutate(Date = as.Date(Date)) %>%
  filter(Country == "EA", Date <= LAST_DATA) %>%
  arrange(Date)

rates <- c(
  eonia  = "Spliced_EONIA_3M",   # EONIA / EUR-STR 3M
  shadow = "True_Policy_Rate"    # EONIA / EUR-STR 3M adjusted with the shadow rate
)
rate_labels <- c(eonia = "EONIA/€STR 3M", shadow = "Shadow-rate adj. policy rate")

specs <- list(
  list(id = "levels_eonia",  trans = "levels",      rate = "eonia"),
  list(id = "levels_shadow", trans = "levels",      rate = "shadow"),
  list(id = "diff_eonia",    trans = "differences", rate = "eonia"),
  list(id = "diff_shadow",   trans = "differences", rate = "shadow")
)
for (i in seq_along(specs)) {
  s <- specs[[i]]
  s$vars <- if (s$trans == "levels") c("Log_IP", "Log_HICP", "Log_Oil", rates[[s$rate]])
            else                     c("df_IP",  "df_HICP",  "Log_Oil", rates[[s$rate]])
  s$prior_mean <- if (s$trans == "levels") rep(MEAN_LEVELS, 4)
                  else c(0, 0, MEAN_LEVELS, MEAN_LEVELS)     # oil and rate stay in levels
  s$label <- sprintf("%s, %s", if (s$trans == "levels") "Levels" else "First differences",
                     rate_labels[[s$rate]])
  s$seed <- SEED + 1000 * i
  specs[[i]] <- s
}

# Forecast origins: last month of the estimation sample
origins <- seq(as.Date(format(FIRST_TARGET - 1, "%Y-%m-01")), LAST_DATA, by = "month")
if (QUICK) origins <- origins[unique(round(seq(1, length(origins), length.out = 4)))]

# Realised inflation (log-difference x 100, i.e. percent)
actual <- data %>%
  transmute(Date, HICP_log = Log_HICP,
            infl_mm = Log_HICP - lag(Log_HICP),
            infl_yy = Log_HICP - lag(Log_HICP, 12))

#==========================================
# One forecast origin
#==========================================
run_origin <- function(job) {
  s <- job$spec
  set.seed(job$seed)
  est <- data %>%
    filter(Date <= job$origin) %>%
    select(Date, all_of(s$vars)) %>%
    tidyr::drop_na()
  Y <- as.matrix(est[, s$vars])

  fit <- bvar_gibbs(Y, p = LAGS, lambda1 = LAMBDA1, lambda3 = LAMBDA3,
                    prior_mean = s$prior_mean, ndraws = NDRAWS, burnin = BURNIN, thin = THIN)
  roots <- max_root(fit)
  paths <- simulate_paths(fit, Y, HORIZON)   # draws x H x 4 (all posterior draws)

  # Inflation paths (percent): month-on-month and year-on-year
  hist_log <- data %>% filter(Date <= job$origin) %>% pull(Log_HICP)
  nd <- dim(paths)[1]
  if (s$trans == "levels") {
    lvl <- cbind(matrix(tail(hist_log, 12), nd, 12, byrow = TRUE), paths[, , 2])
  } else {
    lvl <- tail(hist_log, 1) + t(apply(paths[, , 2, drop = FALSE], 1, cumsum))
    if (HORIZON == 1) lvl <- t(lvl)
    lvl <- cbind(matrix(tail(hist_log, 12), nd, 12, byrow = TRUE), lvl)
  }
  mm <- lvl[, 13:(12 + HORIZON), drop = FALSE] - lvl[, 12:(11 + HORIZON), drop = FALSE]
  yy <- lvl[, 13:(12 + HORIZON), drop = FALSE] - lvl[, 1:HORIZON, drop = FALSE]

  target <- seq(job$origin, by = "month", length.out = HORIZON + 1)[-1]
  # Summaries over (a) all posterior draws and (b) the non-explosive draws only
  summarise_set <- function(idx, variant) {
    summ <- function(m, var) summarise_draws(m[idx, , drop = FALSE]) %>%
      mutate(Variable = var, Date = target)
    bind_rows(
      summ(yy, "Inflation y/y"),
      summ(mm, "Inflation m/m"),
      summ(lvl[, 13:(12 + HORIZON), drop = FALSE], "Log HICP"),
      lapply(seq_along(s$vars), function(k) summ(paths[, , k], s$vars[k]))
    ) %>%
      mutate(Spec = s$id, Origin = job$origin, T_est = nrow(Y) - LAGS,
             Draws = variant, N_draws = length(idx))
  }
  stable <- which(roots < 1)
  out <- summarise_set(seq_len(nd), "all_draws")
  if (length(stable) >= MIN_STABLE) out <- bind_rows(out, summarise_set(stable, "stable_draws"))

  list(forecast = out,
       diag = data.frame(Spec = s$id, Origin = job$origin,
                         T_est = nrow(Y) - LAGS, Sample_start = min(est$Date),
                         Share_explosive = mean(roots >= 1),
                         Median_max_root = median(roots),
                         Stable_draws = length(stable), Draws = nd))
}

if (REPORT_ONLY) {
  message("Report only: reading saved forecasts from ", dirs$data)
  forecasts   <- readRDS(file.path(dirs$data, "forecasts_all.rds"))
  diagnostics <- read_csv(file.path(dirs$data, "estimation_diagnostics.csv"), show_col_types = FALSE)
  origins     <- sort(unique(forecasts$Origin))
  t0 <- Sys.time()
} else {
#==========================================
  # Run all specs x origins in parallel
  #==========================================
  jobs <- list()
  for (s in specs) for (k in seq_along(origins)) {
    jobs[[length(jobs) + 1]] <- list(spec = s, origin = origins[k], seed = s$seed + k)
  }
  message(sprintf("BVAR(%d) forecasts: %d specs x %d origins (%s to %s), horizon %d, %d cores",
                  LAGS, length(specs), length(origins), format(min(origins), "%Y-%m"),
                  format(max(origins), "%Y-%m"), HORIZON, N_CORES))
  message(sprintf("Gibbs: burn-in %d, %d saved draws (thin %d)", BURNIN, NDRAWS, THIN))
  t0 <- Sys.time()
  
  if (N_CORES > 1) {
    cl <- parallel::makeCluster(N_CORES)
    parallel::clusterExport(cl, c("FC_DIR", "data", "LAGS", "LAMBDA1", "LAMBDA3", "NDRAWS",
                                  "BURNIN", "THIN", "HORIZON", "MIN_STABLE"))
    parallel::clusterEvalQ(cl, {
      suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
      source(file.path(FC_DIR, "bvar_forecast_functions.R"), encoding = "UTF-8")
      NULL
    })
    res <- parallel::parLapplyLB(cl, jobs, run_origin)
    parallel::stopCluster(cl)
  } else {
    res <- lapply(jobs, run_origin)
  }
  message(sprintf("Estimation finished in %.1f min",
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  
  forecasts <- bind_rows(lapply(res, `[[`, "forecast")) %>%
    left_join(bind_rows(lapply(specs, function(s)
      data.frame(Spec = s$id, Label = s$label, Transformation = s$trans,
                 Rate = rate_labels[[s$rate]]))), by = "Spec")
  diagnostics <- bind_rows(lapply(res, `[[`, "diag"))
  saveRDS(forecasts, file.path(dirs$data, "forecasts_all.rds"))
  write_csv(forecasts %>% filter(Variable %in% c("Inflation y/y", "Inflation m/m")),
            file.path(dirs$data, "inflation_forecasts.csv.gz"))
  write_csv(diagnostics, file.path(dirs$data, "estimation_diagnostics.csv"))
  write_csv(actual, file.path(dirs$data, "realised_inflation.csv"))
}

#==========================================
# Report: once with all posterior draws, once with non-explosive draws only
#==========================================
VARIANTS <- c(
  all_draws    = "all posterior draws",
  stable_draws = "non-explosive posterior draws only (companion-matrix root < 1)"
)
fc_combined <- forecasts
for (VARIANT in names(VARIANTS)) {
  message("\nReport: ", VARIANTS[[VARIANT]])
  forecasts <- fc_combined %>% filter(Draws == VARIANT)
  dirs$tables  <- file.path(OUT, VARIANT, "tables")
  dirs$figures <- file.path(OUT, VARIANT, "figures")
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  source(file.path(FC_DIR, "report_forecast.R"), encoding = "UTF-8", local = FALSE)
}
forecasts <- fc_combined

writeLines(capture.output(sessionInfo()), file.path(dirs$logs, "sessionInfo.txt"))
message(sprintf("Done in %.1f min. Results in %s",
                as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT))

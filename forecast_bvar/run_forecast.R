#!/usr/bin/env Rscript
###############################################################################
# run_forecast.R
# Recursive (expanding-window) inflation forecasts with BVAR(12) models
#
# Variables : industrial production, HICP, oil prices, policy rate
# Specs     : {levels, first differences} for IP and HICP
#           x {EONIA/EUR-STR 3M, EONIA/EUR-STR 3M adjusted with shadow rates}
#             Oil prices: log level x 100 (as in the thesis VARs)
#             Policy rate: always in levels
#
# Two models per spec and forecast origin:
#  (1) GLP-BVAR   Minnesota prior (own-lag mean 1 for levels, 0 for differences)
#                 + sum-of-coefficients and dummy-initial-observation priors;
#                 hyperparameters (lambda, mu, delta) at their posterior mode
#                 (Giannone, Lenza & Primiceri 2015); COVID-19 volatility
#                 scaling estimated jointly (Lenza & Primiceri 2022)
#  (2) Steady-state BVAR (Villani 2009): the same Minnesota tightness and
#                 COVID scaling, plus an informative prior on the steady state
#                 that anchors long-run inflation (default 2%)
#
# Forecasts : first forecast month 2019:M03 (estimation sample ends 2019:M02),
#             the sample expands by one month per origin up to 2025:M12,
#             horizon 360 months, full predictive density per origin
#
# Usage (from the project folder):
#   Rscript forecast_bvar/run_forecast.R
#   Rscript forecast_bvar/run_forecast.R --quick           # few draws, few origins
#   Rscript forecast_bvar/run_forecast.R --report-only     # tables/figures from saved forecasts
#   Rscript forecast_bvar/run_forecast.R --cores=8 --horizon=360 --start=2019-03
#
# Output: forecast_bvar/results/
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
REPORT_ONLY  <- get_flag("--report-only")
LAGS         <- as.integer(get_value("--lags", "12"))
HORIZON      <- as.integer(get_value("--horizon", "360"))
FIRST_TARGET <- as.Date(paste0(get_value("--start", "2019-03"), "-01"))
LAST_DATA    <- as.Date("2025-12-01")
NDRAWS       <- as.integer(get_value("--ndraws", if (QUICK) "300" else "4000"))
SS_BURNIN    <- as.integer(get_value("--ss-burnin", if (QUICK) "300" else "2000"))
SS_THIN      <- as.integer(get_value("--ss-thin", if (QUICK) "1" else "2"))
SEED         <- as.integer(get_value("--seed", "20190301"))
N_CORES      <- as.integer(get_value("--cores", max(1, min(8, parallel::detectCores() - 1))))
FIG_FORMATS  <- strsplit(get_value("--formats", "png,pdf"), ",")[[1]]
EVAL_H       <- c(1, 3, 6, 12, 24, 36)

# Steady-state priors (annual rates in percent; standard deviations in brackets)
SS <- list(
  infl     = as.numeric(get_value("--ss-inflation", "2")),     # HICP inflation
  infl_sd  = as.numeric(get_value("--ss-inflation-sd", "0.25")),
  ip       = as.numeric(get_value("--ss-ip-growth", "0.5")),   # IP growth
  ip_sd    = as.numeric(get_value("--ss-ip-growth-sd", "1")),
  rate     = as.numeric(get_value("--ss-rate", "2")),          # nominal policy rate
  rate_sd  = as.numeric(get_value("--ss-rate-sd", "0.75")),
  oil_usd  = as.numeric(get_value("--ss-oil", "70")),          # Brent, USD
  oil_sd   = as.numeric(get_value("--ss-oil-sd", "50")),       # in log points x 100
  level_sd = 50                                                # level intercepts (log x 100)
)

#==========================================
# Packages and helpers
#==========================================
pkgs <- c("dplyr", "tidyr", "readr", "ggplot2", "knitr", "kableExtra")
missing_pkgs <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(ggplot2)
  library(knitr); library(kableExtra)
})
source(file.path(FC_DIR, "bvar_forecast_functions.R"), encoding = "UTF-8")

OUT <- file.path(FC_DIR, "results")
dirs <- list(data = file.path(OUT, "data"), logs = file.path(OUT, "logs"),
             tables = file.path(OUT, "estimation", "tables"),
             figures = file.path(OUT, "estimation", "figures"))
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))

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
# Data and specifications
#==========================================
data <- read_csv(file.path(PROJECT_DIR, "data_thesis_r0838656.csv"),
                 show_col_types = FALSE, guess_max = 10000) %>%
  mutate(Date = as.Date(Date)) %>%
  filter(Country == "EA", Date <= LAST_DATA) %>%
  arrange(Date)

rates <- c(eonia = "Spliced_EONIA_3M",     # EONIA / EUR-STR 3M
           shadow = "True_Policy_Rate")    # EONIA / EUR-STR 3M adjusted with the shadow rate
rate_labels <- c(eonia = "EONIA/€STR 3M", shadow = "Shadow-rate adj. policy rate")

specs <- list(
  list(id = "levels_eonia",  trans = "levels",      rate = "eonia"),
  list(id = "levels_shadow", trans = "levels",      rate = "shadow"),
  list(id = "diff_eonia",    trans = "differences", rate = "eonia"),
  list(id = "diff_shadow",   trans = "differences", rate = "shadow")
)
for (i in seq_along(specs)) {
  s <- specs[[i]]
  lev <- s$trans == "levels"
  s$vars <- if (lev) c("Log_IP", "Log_HICP", "Log_Oil", rates[[s$rate]])
            else     c("df_IP",  "df_HICP",  "Log_Oil", rates[[s$rate]])
  # Minnesota prior mean: random walk (1) for levels, white noise (0) for differences
  s$prior_mean <- if (lev) c(1, 1, 1, 1) else c(0, 0, 1, 1)
  s$soc_vars   <- which(s$prior_mean == 1)   # sum-of-coefficients prior on level variables
  s$trend_vars <- if (lev) c(1, 2) else integer(0)   # steady state with trend: log IP, log HICP
  s$label <- sprintf("%s, %s", if (lev) "Levels" else "First differences", rate_labels[[s$rate]])
  s$seed  <- SEED + 1000 * i
  specs[[i]] <- s
}

# Steady-state prior (monthly units of the data: log x 100 per month, rates in %)
ss_prior <- function(s, Y) {
  oil <- 100 * log(SS$oil_usd)
  if (s$trans == "levels") {
    list(mean = c(Y[1, 1], Y[1, 2], oil, SS$rate, SS$ip / 12, SS$infl / 12),
         sd   = c(SS$level_sd, SS$level_sd, SS$oil_sd, SS$rate_sd, SS$ip_sd / 12, SS$infl_sd / 12))
  } else {
    list(mean = c(SS$ip / 12, SS$infl / 12, oil, SS$rate),
         sd   = c(SS$ip_sd / 12, SS$infl_sd / 12, SS$oil_sd, SS$rate_sd))
  }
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
# One forecast origin: GLP-BVAR and steady-state BVAR
#==========================================
run_origin <- function(job) {
  s <- job$spec
  set.seed(job$seed)
  est <- data %>% filter(Date <= job$origin) %>% select(Date, all_of(s$vars)) %>% tidyr::drop_na()
  Y <- as.matrix(est[, s$vars])
  N <- ncol(Y)
  target <- seq(job$origin, by = "month", length.out = HORIZON + 1)[-1]
  hist_log <- data %>% filter(Date <= job$origin) %>% pull(Log_HICP)

  # (1) GLP-BVAR
  glp <- fit_glp(Y, est$Date, LAGS, s$prior_mean, s$soc_vars)
  fut_scale <- covid_scale(target, glp$s, glp$rho)
  dr <- draw_niw(glp$post, NDRAWS)
  paths_glp  <- forecast_glp(dr, Y, LAGS, HORIZON, fut_scale)
  roots_glp  <- max_root(dr$beta, N, LAGS, const = TRUE)

  # (2) Steady-state BVAR with the GLP tightness and COVID scaling
  pr <- ss_prior(s, Y)
  ss <- fit_steady_state(Y, est$Date, LAGS, s$prior_mean, glp$theta[["lambda"]], glp$psi,
                         glp$s, glp$rho, s$trend_vars, pr$mean, pr$sd,
                         ndraws = NDRAWS, burnin = SS_BURNIN, thin = SS_THIN)
  paths_ss <- forecast_ss(ss, Y, HORIZON, fut_scale)
  roots_ss <- max_root(ss$beta, N, LAGS, const = FALSE)

  # Inflation paths (percent): month-on-month and year-on-year
  summarise_model <- function(paths, model) {
    nd <- dim(paths)[1]
    if (s$trans == "levels") {
      lvl <- paths[, , 2]
    } else {
      lvl <- tail(hist_log, 1) + t(apply(paths[, , 2, drop = FALSE], 1, cumsum))
      if (HORIZON == 1) lvl <- t(lvl)
    }
    lvl <- cbind(matrix(tail(hist_log, 12), nd, 12, byrow = TRUE), lvl)
    mm <- lvl[, 13:(12 + HORIZON), drop = FALSE] - lvl[, 12:(11 + HORIZON), drop = FALSE]
    yy <- lvl[, 13:(12 + HORIZON), drop = FALSE] - lvl[, 1:HORIZON, drop = FALSE]
    summ <- function(m, var) summarise_draws(m) %>% mutate(Variable = var, Date = target)
    bind_rows(
      summ(yy, "Inflation y/y"),
      summ(mm, "Inflation m/m"),
      summ(lvl[, 13:(12 + HORIZON), drop = FALSE], "Log HICP"),
      lapply(seq_along(s$vars), function(k) summ(paths[, , k], s$vars[k]))
    ) %>%
      mutate(Spec = s$id, Origin = job$origin, T_est = nrow(Y) - LAGS, Model = model)
  }
  out <- bind_rows(summarise_model(paths_glp, "glp"), summarise_model(paths_ss, "steady_state"))

  # Long-run (steady-state) values in annual terms
  q <- function(x) quantile(x, c(0.16, 0.5, 0.84))
  if (s$trans == "levels") {
    lr_infl <- 12 * ss$psi[, "Psi1_2"]; lr_ip <- 12 * ss$psi[, "Psi1_1"]
  } else {
    lr_infl <- 12 * ss$psi[, "Psi0_2"]; lr_ip <- 12 * ss$psi[, "Psi0_1"]
  }
  lr_rate <- ss$psi[, "Psi0_4"]

  th <- glp$theta
  getth <- function(k) if (k %in% names(th)) th[[k]] else NA_real_
  diag_row <- function(model, roots) data.frame(
    Spec = s$id, Origin = job$origin, Model = model, T_est = nrow(Y) - LAGS,
    Sample_start = min(est$Date),
    Share_root_above_1 = mean(roots >= 1), Share_root_above_1.01 = mean(roots > 1.01),
    Median_max_root = median(roots))
  list(
    forecast = out,
    diag = rbind(diag_row("glp", roots_glp), diag_row("steady_state", roots_ss)),
    hyper = data.frame(Spec = s$id, Origin = job$origin,
                       lambda = getth("lambda"), mu = getth("mu"), delta = getth("delta"),
                       s0 = getth("s0"), s1 = getth("s1"), s2 = getth("s2"),
                       rho = if ("rho" %in% names(th)) th[["rho"]] else NA_real_,
                       log_posterior = glp$logpost, converged = glp$converged),
    steady = data.frame(Spec = s$id, Origin = job$origin,
                        Quantity = rep(c("Inflation (% p.a.)", "IP growth (% p.a.)", "Policy rate (%)"), each = 3),
                        Stat = rep(c("Q16", "Q50", "Q84"), 3),
                        Value = c(q(lr_infl), q(lr_ip), q(lr_rate))))
}

#==========================================
# Estimate all specs x origins in parallel (or reload)
#==========================================
if (REPORT_ONLY) {
  message("Report only: reading saved forecasts from ", dirs$data)
  forecasts   <- readRDS(file.path(dirs$data, "forecasts_all.rds"))
  diagnostics <- read_csv(file.path(dirs$data, "estimation_diagnostics.csv"), show_col_types = FALSE)
  hyper       <- read_csv(file.path(dirs$data, "hyperparameters.csv"), show_col_types = FALSE)
  steady      <- read_csv(file.path(dirs$data, "steady_state_posterior.csv"), show_col_types = FALSE)
  origins     <- sort(unique(forecasts$Origin))
  t0 <- Sys.time()
} else {
  jobs <- list()
  for (s in specs) for (k in seq_along(origins)) {
    jobs[[length(jobs) + 1]] <- list(spec = s, origin = origins[k], seed = s$seed + k)
  }
  message(sprintf("BVAR(%d) forecasts: %d specs x %d origins (%s to %s), horizon %d, %d cores",
                  LAGS, length(specs), length(origins), format(min(origins), "%Y-%m"),
                  format(max(origins), "%Y-%m"), HORIZON, N_CORES))
  message(sprintf("GLP: %d posterior draws | steady state: burn-in %d, %d draws (thin %d)",
                  NDRAWS, SS_BURNIN, NDRAWS, SS_THIN))
  t0 <- Sys.time()
  if (N_CORES > 1) {
    cl <- parallel::makeCluster(N_CORES)
    parallel::clusterExport(cl, c("FC_DIR", "data", "LAGS", "NDRAWS", "SS_BURNIN", "SS_THIN",
                                  "HORIZON", "SS", "ss_prior"))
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

  forecasts   <- bind_rows(lapply(res, `[[`, "forecast"))
  diagnostics <- bind_rows(lapply(res, `[[`, "diag"))
  hyper       <- bind_rows(lapply(res, `[[`, "hyper"))
  steady      <- bind_rows(lapply(res, `[[`, "steady"))
  saveRDS(forecasts, file.path(dirs$data, "forecasts_all.rds"))
  write_csv(forecasts %>% filter(Variable %in% c("Inflation y/y", "Inflation m/m")),
            file.path(dirs$data, "inflation_forecasts.csv.gz"))
  write_csv(diagnostics, file.path(dirs$data, "estimation_diagnostics.csv"))
  write_csv(hyper, file.path(dirs$data, "hyperparameters.csv"))
  write_csv(steady, file.path(dirs$data, "steady_state_posterior.csv"))
  write_csv(actual, file.path(dirs$data, "realised_inflation.csv"))
}

forecasts <- forecasts %>%
  select(-any_of(c("Label", "Transformation", "Rate"))) %>%
  left_join(bind_rows(lapply(specs, function(s)
    data.frame(Spec = s$id, Label = s$label, Transformation = s$trans,
               Rate = rate_labels[[s$rate]]))), by = "Spec")
spec_label <- setNames(sapply(specs, `[[`, "label"), sapply(specs, `[[`, "id"))

#==========================================
# Estimation results shared by both models: hyperparameters, steady states
#==========================================
hyp_long <- hyper %>%
  select(Spec, Origin, lambda, mu, delta, s0, s1, s2, rho) %>%
  pivot_longer(-c(Spec, Origin), names_to = "Hyperparameter", values_to = "Value") %>%
  filter(!is.na(Value)) %>%
  mutate(Label = factor(spec_label[Spec], levels = spec_label),
         Hyperparameter = factor(Hyperparameter,
                                 levels = c("lambda", "mu", "delta", "s0", "s1", "s2", "rho"),
                                 labels = c("lambda (tightness)", "mu (sum of coefficients)",
                                            "delta (initial observation)", "s0 (Mar 2020)",
                                            "s1 (Apr 2020)", "s2 (May 2020)", "rho (decay)")))
p_hyp <- ggplot(hyp_long, aes(x = Origin, y = Value, color = Label)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~ Hyperparameter, scales = "free_y", ncol = 3) +
  labs(title = "GLP hyperparameters at each forecast origin (posterior mode)",
       x = "End of estimation sample", y = NULL) +
  theme_bw() + theme(legend.position = "bottom", legend.title = element_blank(),
                     strip.background = element_rect(fill = "grey95", color = NA)) +
  guides(color = guide_legend(nrow = 2))
save_plot(p_hyp, "Hyperparameters_by_Origin", 11, 8)

sel_origins <- unique(c(min(origins), as.Date(c("2020-02-01", "2020-12-01", "2022-12-01")), max(origins)))
sel_origins <- sel_origins[sel_origins %in% origins]
hyp_tab <- hyper %>%
  filter(Origin %in% sel_origins) %>%
  mutate(Model = tex_escape(spec_label[Spec]), Origin = format(Origin, "%Y:M%m"),
         across(c(lambda, mu, delta, s0, s1, s2, rho), ~ ifelse(is.na(.x), "--", sprintf("%.3f", .x)))) %>%
  arrange(match(Spec, names(spec_label)), Origin) %>%
  select(Model, Origin, `$\\lambda$` = lambda, `$\\mu$` = mu, `$\\delta$` = delta,
         `$s_0$` = s0, `$s_1$` = s1, `$s_2$` = s2, `$\\rho$` = rho)
save_tex(
  kbl(hyp_tab, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      caption = "Posterior-mode hyperparameters of the GLP-BVAR at selected forecast origins",
      label = "fc_hyper") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8) %>%
    footnote(general = c(
      "$\\\\lambda$: Minnesota tightness; $\\\\mu$: sum-of-coefficients; $\\\\delta$: dummy initial observation (Giannone, Lenza \\\\& Primiceri, 2015).",
      "$s_0, s_1, s_2$: volatility scaling in March--May 2020, decaying at rate $\\\\rho$ (Lenza \\\\& Primiceri, 2022); -- = not yet in the sample.",
      "Origin: last month of the estimation sample."),
      escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "GLP_Hyperparameters")

ss_tab <- steady %>%
  filter(Origin %in% sel_origins) %>%
  pivot_wider(names_from = Stat, values_from = Value) %>%
  mutate(Cell = sprintf("%.2f [%.2f, %.2f]", Q50, Q16, Q84),
         Model = tex_escape(spec_label[Spec]), Origin = format(Origin, "%Y:M%m")) %>%
  select(Model, Origin, Quantity, Cell) %>%
  pivot_wider(names_from = Quantity, values_from = Cell) %>%
  arrange(match(Model, tex_escape(spec_label)), Origin)
save_tex(
  kbl(ss_tab, format = "latex", booktabs = TRUE, escape = TRUE, linesep = "",
      caption = "Posterior steady state of the steady-state BVAR at selected forecast origins",
      label = "fc_steady") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 8) %>%
    footnote(general = c(
      sprintf("Prior (mean, s.d.): inflation %.2g%% (%.2g), IP growth %.2g%% (%.2g), policy rate %.2g%% (%.2g), oil USD %.0f (%.0f log points).",
              SS$infl, SS$infl_sd, SS$ip, SS$ip_sd, SS$rate, SS$rate_sd, SS$oil_usd, SS$oil_sd),
      "Levels specifications: steady state with linear trend in log IP and log HICP (trend slope = long-run growth).",
      "Posterior median, 68\\\\% band in brackets."),
      escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "Steady_State_Posterior")

#==========================================
# Report per model
#==========================================
VARIANTS <- c(
  glp          = "GLP-BVAR (SOC + DIO priors, hyperparameters by marginal likelihood, COVID scaling)",
  steady_state = "steady-state BVAR (GLP tightness and COVID scaling, steady-state prior)"
)
fc_combined <- forecasts
diag_combined <- diagnostics
for (VARIANT in names(VARIANTS)) {
  message("\nReport: ", VARIANTS[[VARIANT]])
  forecasts   <- fc_combined %>% filter(Model == VARIANT)
  diagnostics <- diag_combined %>% filter(Model == VARIANT)
  dirs$tables  <- file.path(OUT, VARIANT, "tables")
  dirs$figures <- file.path(OUT, VARIANT, "figures")
  invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
  source(file.path(FC_DIR, "report_forecast.R"), encoding = "UTF-8", local = FALSE)
}
forecasts <- fc_combined; diagnostics <- diag_combined

#==========================================
# Model comparison: GLP vs steady state (y/y inflation)
#==========================================
dirs$tables  <- file.path(OUT, "comparison", "tables")
dirs$figures <- file.path(OUT, "comparison", "figures")
invisible(lapply(dirs, dir.create, recursive = TRUE, showWarnings = FALSE))
cmp <- bind_rows(lapply(names(VARIANTS), function(v)
  read_csv(file.path(OUT, v, "forecast_evaluation.csv"), show_col_types = FALSE) %>%
    mutate(Model = v))) %>%
  filter(Variable == "Inflation y/y") %>%
  mutate(Label = ifelse(Spec == "random_walk", "Random walk", Label)) %>%
  distinct(Label, Horizon, Model, .keep_all = TRUE) %>%
  filter(!(Spec == "random_walk" & Model == "steady_state"))
cmp_tab <- cmp %>%
  mutate(Row = ifelse(Spec == "random_walk", "Random walk",
                      paste0(Label, ifelse(Model == "glp", " -- GLP", " -- steady state"))),
         ord = ifelse(Spec == "random_walk", 99, match(Spec, names(spec_label)) * 2 + (Model == "steady_state"))) %>%
  select(Row, ord, Horizon, Rel_RMSE) %>%
  pivot_wider(names_from = Horizon, values_from = Rel_RMSE) %>%
  arrange(ord) %>% select(-ord)
cmp_tab[-1] <- lapply(cmp_tab[-1], function(x) sprintf("%.3f", x))
colnames(cmp_tab) <- c("Model", paste0("$h=", EVAL_H, "$"))
cmp_tab$Model <- tex_escape(cmp_tab$Model)
save_tex(
  kbl(cmp_tab, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      align = c("l", rep("c", length(EVAL_H))),
      caption = "Relative RMSE of year-on-year inflation forecasts: GLP-BVAR vs steady-state BVAR (random walk = 1)",
      label = "fc_compare") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 9) %>%
    add_header_above(c(" " = 1, "Forecast horizon (months)" = length(EVAL_H))) %>%
    footnote(general = "Point forecast: posterior predictive median. Random walk: last observed inflation rate.",
             escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "Relative_RMSE_GLP_vs_Steady_State")

latest_cmp <- fc_combined %>%
  filter(Origin == max(origins), Variable == "Inflation y/y") %>%
  mutate(Label = factor(spec_label[Spec], levels = spec_label),
         Model = factor(Model, levels = names(VARIANTS), labels = c("GLP-BVAR", "Steady-state BVAR")))
p_cmp <- ggplot(latest_cmp, aes(x = Date)) +
  geom_ribbon(aes(ymin = Q16, ymax = Q84, fill = Model), alpha = 0.25) +
  geom_line(aes(y = Q50, color = Model), linewidth = 0.8) +
  geom_line(data = actual %>% filter(Date >= as.Date("2015-01-01"), !is.na(infl_yy)),
            aes(y = infl_yy), color = "black", linewidth = 0.6) +
  geom_hline(yintercept = SS$infl, linetype = "dashed", color = "grey30") +
  facet_wrap(~ Label, ncol = 2, scales = "free_y") +
  scale_color_manual(values = c("GLP-BVAR" = "#1f78b4", "Steady-state BVAR" = "#e31a1c")) +
  scale_fill_manual(values = c("GLP-BVAR" = "#1f78b4", "Steady-state BVAR" = "#e31a1c")) +
  labs(title = sprintf("Inflation forecast with data up to %s: GLP vs steady-state BVAR",
                       format(max(origins), "%Y:M%m")),
       subtitle = "Median and 68% predictive band; dashed: steady-state prior mean",
       x = NULL, y = "Year-on-year HICP inflation (%)") +
  theme_bw() + theme(legend.position = "bottom", legend.title = element_blank(),
                     strip.background = element_rect(fill = "grey95", color = NA))
save_plot(p_cmp, "Latest_Forecast_GLP_vs_Steady_State", 11, 7.5)

writeLines(capture.output(sessionInfo()), file.path(dirs$logs, "sessionInfo.txt"))
message(sprintf("Done in %.1f min. Results in %s",
                as.numeric(difftime(Sys.time(), t0, units = "mins")), OUT))

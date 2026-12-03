###############################################################################
# report_forecast.R
# Tables and figures for one set of forecasts. Sourced by run_forecast.R once
# per variant (all posterior draws / non-explosive draws only); expects
# `forecasts`, `diagnostics`, `actual`, `specs`, `origins`, `dirs`, `VARIANT`
# and `VARIANTS` in the calling environment.
###############################################################################

spec_levels <- sapply(specs, `[[`, "label")
model_cols  <- c("#1f78b4", "#a6cee3", "#e31a1c", "#fb9a99")
names(model_cols) <- spec_levels

#==========================================
# Forecast evaluation (y/y and m/m inflation)
#==========================================
eval_df <- forecasts %>%
  filter(Variable %in% c("Inflation y/y", "Inflation m/m"), Horizon %in% EVAL_H) %>%
  inner_join(actual %>% select(Date, infl_mm, infl_yy), by = "Date") %>%
  mutate(Actual = ifelse(Variable == "Inflation y/y", infl_yy, infl_mm),
         Error  = Q50 - Actual,
         In68   = Actual >= Q16 & Actual <= Q84,
         In90   = Actual >= Q05 & Actual <= Q95)

# Random-walk benchmark: last observed inflation rate
rw <- expand.grid(Origin = origins, Horizon = EVAL_H) %>%
  mutate(Date = as.Date(sapply(seq_along(Origin), function(i)
    seq(Origin[i], by = "month", length.out = Horizon[i] + 1)[Horizon[i] + 1]),
    origin = "1970-01-01")) %>%
  left_join(actual %>% select(Origin = Date, rw_yy = infl_yy, rw_mm = infl_mm), by = "Origin") %>%
  inner_join(actual %>% select(Date, infl_yy, infl_mm), by = "Date") %>%
  transmute(Origin, Horizon, err_yy = rw_yy - infl_yy, err_mm = rw_mm - infl_mm)

scores <- eval_df %>%
  group_by(Variable, Spec, Label, Horizon) %>%
  summarise(N = n(), RMSE = sqrt(mean(Error^2)), MAE = mean(abs(Error)), Bias = mean(Error),
            Cover68 = 100 * mean(In68), Cover90 = 100 * mean(In90), .groups = "drop")
rw_scores <- bind_rows(
  rw %>% group_by(Horizon) %>% summarise(N = n(), RMSE = sqrt(mean(err_yy^2)),
                                         MAE = mean(abs(err_yy)), Bias = mean(err_yy)) %>%
    mutate(Variable = "Inflation y/y"),
  rw %>% group_by(Horizon) %>% summarise(N = n(), RMSE = sqrt(mean(err_mm^2)),
                                         MAE = mean(abs(err_mm)), Bias = mean(err_mm)) %>%
    mutate(Variable = "Inflation m/m")
) %>% mutate(Spec = "random_walk", Label = "Random walk")
scores <- bind_rows(scores, rw_scores) %>%
  group_by(Variable, Horizon) %>%
  mutate(Rel_RMSE = RMSE / RMSE[Spec == "random_walk"]) %>%
  ungroup()
write_csv(scores, file.path(OUT, VARIANT, "forecast_evaluation.csv"))

#==========================================
# LaTeX tables
#==========================================
score_table <- function(var, metric, digits, caption, label, note) {
  d <- scores %>%
    filter(Variable == var) %>%
    mutate(Label = factor(Label, levels = c(spec_levels, "Random walk"))) %>%
    select(Label, Horizon, value = all_of(metric)) %>%
    pivot_wider(names_from = Horizon, values_from = value, names_prefix = "h=") %>%
    arrange(Label)
  n_row <- scores %>% filter(Variable == var, Spec == specs[[1]]$id) %>% arrange(Horizon)
  colnames(d) <- c("Model", paste0("$h=", sub("h=", "", colnames(d)[-1]), "$"))
  d$Model <- tex_escape(as.character(d$Model))
  d[-1] <- lapply(d[-1], function(x) sprintf(paste0("%.", digits, "f"), x))
  d <- rbind(d, c("Number of forecasts", as.character(n_row$N)))
  kbl(d, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      align = c("l", rep("c", length(EVAL_H))), caption = caption, label = label) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 9) %>%
    add_header_above(c(" " = 1, "Forecast horizon (months)" = length(EVAL_H))) %>%
    row_spec(length(spec_levels) + 1, hline_after = TRUE) %>%
    footnote(general = note, escape = FALSE, general_title = "Notes:", threeparttable = TRUE)
}
eval_note <- sprintf(paste(
  "Expanding-window forecasts, first target month %s, last data %s.",
  "Point forecast: posterior predictive median. Inflation in percent (log-difference $\\\\times$ 100).",
  "Random walk: last observed inflation rate.",
  sprintf("Predictive density from %s.", VARIANTS[[VARIANT]])),
  format(FIRST_TARGET, "%Y:M%m"), format(LAST_DATA, "%Y:M%m"))

save_tex(score_table("Inflation y/y", "RMSE", 3, "RMSE of year-on-year HICP inflation forecasts",
                     "fc_rmse_yy", eval_note), "Forecast_RMSE_Inflation_YoY")
save_tex(score_table("Inflation y/y", "Rel_RMSE", 3,
                     "Relative RMSE of year-on-year HICP inflation forecasts (random walk = 1)",
                     "fc_relrmse_yy", eval_note), "Forecast_Relative_RMSE_Inflation_YoY")
save_tex(score_table("Inflation y/y", "MAE", 3, "MAE of year-on-year HICP inflation forecasts",
                     "fc_mae_yy", eval_note), "Forecast_MAE_Inflation_YoY")
save_tex(score_table("Inflation y/y", "Bias", 3,
                     "Bias (forecast $-$ realised) of year-on-year HICP inflation forecasts",
                     "fc_bias_yy", eval_note), "Forecast_Bias_Inflation_YoY")
save_tex(score_table("Inflation m/m", "RMSE", 3, "RMSE of month-on-month HICP inflation forecasts",
                     "fc_rmse_mm", eval_note), "Forecast_RMSE_Inflation_MoM")

# Coverage of the predictive bands
cov <- scores %>%
  filter(Variable == "Inflation y/y", Spec != "random_walk") %>%
  mutate(Label = factor(Label, levels = spec_levels),
         Cell = sprintf("%.0f / %.0f", Cover68, Cover90)) %>%
  select(Label, Horizon, Cell) %>%
  pivot_wider(names_from = Horizon, values_from = Cell) %>% arrange(Label)
colnames(cov) <- c("Model", paste0("$h=", EVAL_H, "$"))
cov$Model <- tex_escape(as.character(cov$Model))
save_tex(
  kbl(cov, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      align = c("l", rep("c", length(EVAL_H))),
      caption = "Coverage of the 68\\% / 90\\% predictive bands, year-on-year inflation (\\%)",
      label = "fc_coverage") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 9) %>%
    footnote(general = "Share of realised inflation rates inside the 68\\\\% and 90\\\\% predictive bands; nominal 68 / 90.",
             escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "Forecast_Band_Coverage_Inflation_YoY")

# Latest forecast (last origin), selected horizons up to 360 months
last_origin <- max(origins)
sel_h <- intersect(c(1, 6, 12, 24, 36, 60, 120, 240, 360), seq_len(HORIZON))
latest <- forecasts %>%
  filter(Origin == last_origin, Variable == "Inflation y/y", Horizon %in% sel_h) %>%
  mutate(Label = factor(Label, levels = spec_levels),
         Cell = sprintf("%.2f [%.2f, %.2f]", Q50, Q16, Q84)) %>%
  select(Label, Horizon, Cell) %>%
  pivot_wider(names_from = Label, values_from = Cell) %>%
  arrange(Horizon) %>%
  mutate(Target = format(seq(last_origin, by = "month", length.out = max(sel_h) + 1)[Horizon + 1], "%Y:M%m")) %>%
  select(Horizon, Target, everything())
colnames(latest) <- c("$h$", "Target month", tex_escape(colnames(latest)[-(1:2)]))
save_tex(
  kbl(latest, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      align = c("r", "l", rep("c", length(specs))),
      caption = sprintf("Year-on-year HICP inflation forecast made with data up to %s (\\%%)",
                        format(last_origin, "%Y:M%m")),
      label = "fc_latest") %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 9) %>%
    footnote(general = "Posterior predictive median, 68\\\\% band in brackets.",
             escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "Latest_Inflation_Forecast")

# Specification and diagnostics
spec_tab <- bind_rows(lapply(specs, function(s) {
  d <- diagnostics %>% filter(Spec == s$id)
  data.frame(
    Model = tex_escape(s$label),
    Variables = tex_escape(paste(s$vars, collapse = ", ")),
    `Own-lag prior mean` = paste(s$prior_mean, collapse = ", "),
    `First sample` = format(min(d$Sample_start), "%Y:M%m"),
    `T (first / last origin)` = sprintf("%d / %d", min(d$T_est), max(d$T_est)),
    `Median max. root` = sprintf("%.4f", median(d$Median_max_root)),
    `Draws with root $>1.01$ (\\%)` = sprintf("%.1f", 100 * mean(d$`Share_root_above_1.01`)),
    check.names = FALSE)
}))
model_note <- if (VARIANT == "glp") c(
  "Conjugate Normal-inverse-Wishart Minnesota prior (lag decay 2 in variances) with sum-of-coefficients prior on the level variables and a dummy-initial-observation prior.",
  "Hyperparameters $\\\\lambda$, $\\\\mu$, $\\\\delta$ and the COVID-19 scaling set to their posterior mode at every origin (Giannone, Lenza \\\\& Primiceri, 2015; Lenza \\\\& Primiceri, 2022).",
  sprintf("%d independent draws from the posterior at every origin.", NDRAWS)
) else c(
  "Steady-state BVAR (Villani, 2009): VAR(12) in deviations from the steady state; Minnesota tightness and COVID-19 scaling from the GLP-BVAR at the same origin.",
  sprintf("Steady-state prior: inflation %.2g\\\\%% p.a. (s.d. %.2g), IP growth %.2g\\\\%% (s.d. %.2g), policy rate %.2g\\\\%% (s.d. %.2g); levels specifications with a linear trend in log IP and log HICP.",
          SS$infl, SS$infl_sd, SS$ip, SS$ip_sd, SS$rate, SS$rate_sd),
  sprintf("Gibbs sampler: %d burn-in, %d saved draws, thinning %d.", SS_BURNIN, NDRAWS, SS_THIN)
)
save_tex(
  kbl(spec_tab, format = "latex", booktabs = TRUE, escape = FALSE, linesep = "",
      caption = sprintf("BVAR(%d) forecasting models: %s", LAGS, tex_escape(VARIANTS[[VARIANT]])),
      label = paste0("fc_specs_", VARIANT)) %>%
    kable_styling(latex_options = c("hold_position", "scale_down"), font_size = 9) %>%
    footnote(general = c(model_note,
      "Max. root: largest modulus of the companion matrix per posterior draw (median over draws and origins).",
      "Variables are log levels $\\\\times$ 100 (Log\\\\_), first differences of those (df\\\\_) or rates in percent."),
      escape = FALSE, general_title = "Notes:", threeparttable = TRUE),
  "Model_Specifications")

#==========================================
# Figures
#==========================================
theme_fc <- theme_bw() +
  theme(legend.position = "bottom", legend.title = element_blank(),
        strip.background = element_rect(fill = "grey95", color = NA),
        strip.text = element_text(face = "bold"), panel.grid.minor = element_blank())
hist_df <- actual %>% filter(Date >= as.Date("2010-01-01"), !is.na(infl_yy))

# 1) Fan charts of the latest forecast over the full horizon
fan <- forecasts %>% filter(Origin == last_origin, Variable == "Inflation y/y") %>%
  mutate(Label = factor(Label, levels = spec_levels))
fan_plot <- function(df, title, hist_from) {
  ggplot(df, aes(x = Date)) +
    geom_ribbon(aes(ymin = Q05, ymax = Q95), fill = "steelblue", alpha = 0.18) +
    geom_ribbon(aes(ymin = Q16, ymax = Q84), fill = "steelblue", alpha = 0.35) +
    geom_line(aes(y = Q50), color = "navy", linewidth = 0.8) +
    geom_line(data = actual %>% filter(Date >= hist_from, !is.na(infl_yy)),
              aes(y = infl_yy), color = "black", linewidth = 0.6) +
    geom_hline(yintercept = 2, linetype = "dashed", color = "firebrick") +
    facet_wrap(~ Label, ncol = 2, scales = "free_y") +
    labs(title = title,
         subtitle = sprintf("Data up to %s; median with 68%% and 90%% bands; dashed: 2%% target; %s",
                            format(last_origin, "%Y:M%m"), VARIANTS[[VARIANT]]),
         x = NULL, y = "Year-on-year HICP inflation (%)") +
    theme_fc
}
save_plot(fan_plot(fan, sprintf("BVAR(%d) inflation forecast, %d-month horizon", LAGS, HORIZON),
                   as.Date("2010-01-01")),
          "Latest_Forecast_Fan_Full_Horizon", 11, 7.5)
save_plot(fan_plot(fan %>% filter(Horizon <= 60), "BVAR inflation forecast, first 5 years",
                   as.Date("2015-01-01")),
          "Latest_Forecast_Fan_5_Years", 11, 7.5)

# 2) All recursive forecast paths (first 36 months) against realised inflation
paths36 <- forecasts %>%
  filter(Variable == "Inflation y/y", Horizon <= 36) %>%
  mutate(Label = factor(Label, levels = spec_levels))
p_spag <- ggplot(paths36, aes(x = Date, y = Q50, group = Origin)) +
  geom_line(aes(color = as.numeric(Origin)), linewidth = 0.35, alpha = 0.8) +
  geom_line(data = actual %>% filter(Date >= as.Date("2016-01-01"), !is.na(infl_yy)),
            aes(x = Date, y = infl_yy), inherit.aes = FALSE, color = "black", linewidth = 0.9) +
  facet_wrap(~ Label, ncol = 2, scales = "free_y") +
  scale_color_viridis_c(guide = "none") +
  labs(title = "Recursive BVAR inflation forecasts (median paths, 36 months ahead)",
       subtitle = "One line per forecast origin (2019:M02 - 2025:M12, dark to light); black: realised",
       x = NULL, y = "Year-on-year HICP inflation (%)") +
  theme_fc
save_plot(p_spag, "Recursive_Forecast_Paths", 11, 7.5)

# 3) h-step-ahead forecasts against realised inflation
hstep <- eval_df %>% filter(Variable == "Inflation y/y", Horizon %in% c(1, 6, 12, 24)) %>%
  mutate(Label = factor(Label, levels = spec_levels),
         HLab = factor(paste0("h = ", Horizon), levels = paste0("h = ", c(1, 6, 12, 24))))
p_hstep <- ggplot(hstep, aes(x = Date)) +
  geom_line(data = actual %>% filter(Date >= FIRST_TARGET, !is.na(infl_yy)),
            aes(y = infl_yy, linetype = "Realised"), color = "black", linewidth = 0.8) +
  geom_line(aes(y = Q50, color = Label), linewidth = 0.6) +
  facet_wrap(~ HLab, ncol = 2, scales = "free_y") +
  scale_color_manual(values = model_cols) +
  labs(title = "h-month-ahead forecasts of year-on-year inflation",
       x = NULL, y = "Year-on-year HICP inflation (%)", linetype = NULL) +
  theme_fc + guides(color = guide_legend(nrow = 2))
save_plot(p_hstep, "H_Step_Forecasts_vs_Realised", 11, 7.5)

# 4) RMSE by horizon
p_rmse <- scores %>%
  filter(Variable == "Inflation y/y") %>%
  mutate(Label = factor(Label, levels = c(spec_levels, "Random walk"))) %>%
  ggplot(aes(x = Horizon, y = RMSE, color = Label)) +
  geom_line(linewidth = 0.8) + geom_point() +
  scale_color_manual(values = c(model_cols, "Random walk" = "black")) +
  scale_x_continuous(breaks = EVAL_H) +
  labs(title = "Forecast accuracy: RMSE of year-on-year inflation",
       x = "Forecast horizon (months)", y = "RMSE (pp)") +
  theme_fc + guides(color = guide_legend(nrow = 2))
save_plot(p_rmse, "RMSE_by_Horizon", 9, 6)


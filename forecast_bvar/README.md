# Inflation forecasts with a standard BVAR(12)

Recursive out-of-sample forecasts of euro-area HICP inflation with a standard
Bayesian VAR, separate from the thesis pipeline.

```bash
Rscript forecast_bvar/run_forecast.R            # full run (~1 hour on 4 cores)
Rscript forecast_bvar/run_forecast.R --quick    # quick test: few draws, 4 origins
Rscript forecast_bvar/run_forecast.R --report-only   # rebuild tables/figures from saved forecasts
```

## Models

Four specifications, each with 12 lags and a constant:

| Specification | IP, HICP | Oil prices | Policy rate |
|---|---|---|---|
| Levels, EONIA/€STR 3M | log level × 100 | log level × 100 | EONIA/€STR 3M (spliced) |
| Levels, shadow-rate adj. policy rate | log level × 100 | log level × 100 | EONIA/€STR 3M, replaced by the shadow rate when lower (`True_Policy_Rate`) |
| First differences, EONIA/€STR 3M | Δ log × 100 (monthly growth) | log level × 100 | EONIA/€STR 3M |
| First differences, shadow-rate adj. policy rate | Δ log × 100 | log level × 100 | `True_Policy_Rate` |

Oil prices are used as in the thesis VARs (log level × 100). The policy rate
is never differenced. Both policy rates are 3-month rates, so the two
versions differ only in the shadow-rate adjustment.

**Prior and estimation.** The same Minnesota prior as the thesis BVARs: overall
tightness 0.2, lag decay 1, prior scale from AR(1) regressions, diffuse prior
on the constant and an inverse-Wishart prior on the error covariance. The
own-first-lag prior mean is 0.9 for variables in levels (as in the thesis) and
0 for first differences. Gibbs sampler with 4000 burn-in and 4000 saved draws
(every 4th draw). There are no high-frequency surprises, so there is no
block exogeneity.

**Forecast design.** Expanding window: the first model is estimated on data up
to 2019:M02 and forecasts from 2019:M03 onwards. Each later origin adds one
month, up to data through 2025:M12 (83 origins per specification). Every
origin produces a 360-month predictive density: one simulated future path
per posterior draw, including the shocks.

Inflation is computed from the simulated HICP paths: month-on-month
= Δ log HICP × 100, year-on-year = 12-month log difference × 100 (percent).

## Results (`forecast_bvar/results/`)

Long horizons expose explosive posterior draws (largest companion-matrix
root ≥ 1), mainly in the levels models after the 2022 inflation surge. The
report is therefore produced twice:

- `all_draws/` – the predictive density from all posterior draws
- `stable_draws/` – only non-explosive draws (origins with fewer than 100 such
  draws are left out of this variant)

Each folder contains:

- `tables/` (LaTeX): RMSE, relative RMSE (random walk = 1), MAE and bias of
  year-on-year inflation forecasts at horizons 1, 3, 6, 12, 24 and 36 months;
  RMSE of month-on-month inflation; coverage of the 68% / 90% bands; the
  latest forecast (data up to 2025:M12) at horizons up to 360 months; and the
  model specifications with the share of explosive draws.
- `figures/` (PNG + PDF): fan charts of the latest forecast (full 360 months
  and first 5 years); recursive 36-month forecast paths against realised
  inflation; h-step-ahead forecasts against realised inflation; and RMSE by
  horizon.
- `forecast_evaluation.csv`: all evaluation statistics.

`data/` has the forecasts of every specification and origin (`forecasts_all.rds`:
all variables, quantiles 5/16/50/84/95 and the mean, per horizon;
`inflation_forecasts.csv.gz`: inflation only), estimation diagnostics per
origin, and realised inflation. The two forecast files (about 90 MB) are not
kept in git; a full run recreates them.

The LaTeX tables need the packages in `results/latex_preamble.tex` of the main
project.

## Options

```
--lags=12  --lambda1=0.2  --lambda3=1  --prior-mean-levels=0.9
--horizon=360  --start=2019-03          first forecast month
--burnin=4000  --ndraws=4000  --thin=4  --seed=20190301
--min-stable=100   --cores=N   --formats=png,pdf
```

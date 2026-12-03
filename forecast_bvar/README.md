# Inflation forecasts with BVAR(12) models

Recursive out-of-sample forecasts of euro-area HICP inflation, separate from
the thesis pipeline.

```bash
Rscript forecast_bvar/run_forecast.R                 # full run (~1.5 hours on 4 cores)
Rscript forecast_bvar/run_forecast.R --quick         # quick test: few draws, 4 origins
Rscript forecast_bvar/run_forecast.R --report-only   # rebuild tables/figures from saved forecasts
```

## Specifications

Four variable sets, each a VAR with 12 lags:

| Specification | IP, HICP | Oil prices | Policy rate |
|---|---|---|---|
| Levels, EONIA/€STR 3M | log level × 100 | log level × 100 | EONIA/€STR 3M (spliced) |
| Levels, shadow-rate adj. policy rate | log level × 100 | log level × 100 | EONIA/€STR 3M, replaced by the shadow rate when lower (`True_Policy_Rate`) |
| First differences, EONIA/€STR 3M | Δ log × 100 (monthly growth) | log level × 100 | EONIA/€STR 3M |
| First differences, shadow-rate adj. policy rate | Δ log × 100 | log level × 100 | `True_Policy_Rate` |

Oil prices are used as in the thesis VARs (log level × 100). The policy rate is
never differenced. Both policy rates are 3-month rates, so the two versions
differ only in the shadow-rate adjustment.

## Models

Every specification is estimated with two models at every forecast origin.

**1. GLP-BVAR** (`results/glp/`)

- Conjugate Normal-inverse-Wishart **Minnesota prior** (Kadiyala & Karlsson
  1997): own-first-lag prior mean **1** (random walk) for variables in levels,
  **0** for first differences. The prior variance of the coefficient on lag *l*
  of variable *j* in equation *i* is λ² Σᵢᵢ / (l² ψⱼ), so its standard deviation
  is ≈ λ σᵢ / (l σⱼ). ψ is the AR(1) residual variance, and the constant gets a
  diffuse prior.
- **Sum-of-coefficients prior** (Doan, Litterman & Sims 1984) on the level
  variables and **dummy-initial-observation prior** (Sims 1993), implemented with
  dummy observations.
- **Hyperparameters** λ (tightness), μ (sum of coefficients) and δ (initial
  observation) are set at every origin to the mode of their posterior. That is
  the closed-form marginal likelihood × Gamma hyperpriors (modes 0.2, 1, 1;
  s.d. 0.4, 1, 1), as in **Giannone, Lenza & Primiceri (2015)**.
- **COVID-19 volatility** (**Lenza & Primiceri 2022**): the shock covariance is
  scaled by s₀, s₁, s₂ in March, April and May 2020, and by 1 + (s₂ − 1)ρ^(t−May 2020)
  afterwards. The scales are estimated jointly with the other hyperparameters
  (Pareto(1,1) prior on s, Beta prior with mode 0.8 and s.d. 0.2 on ρ), and the
  decaying scale is also applied to future shocks.
- 4000 independent posterior draws (no MCMC needed).

**2. Steady-state BVAR** (`results/steady_state/`), **Villani (2009)**

- The VAR is written in deviations from a steady state: yₜ − Ψdₜ follows a
  VAR(12) without constant. Ψ gets an informative prior that anchors the long
  run:
  - inflation 2% p.a. (s.d. 0.25), IP growth 0.5% p.a. (s.d. 1), policy
    rate 2% (s.d. 0.75), oil USD 70 (loose);
  - in the levels specifications, log IP and log HICP have a linear trend whose
    slope is the long-run growth rate (prior as above).
- Minnesota tightness λ and COVID scaling are taken from the GLP-BVAR at the
  same origin. The sum-of-coefficients and initial-observation dummies are not
  used here, because they act on the constant, which the steady-state prior
  replaces.
- Gibbs sampler: 2000 burn-in, 4000 saved draws (every 2nd).

## Forecast design

Expanding window: the first model is estimated on data up to 2019:M02 and
forecasts from 2019:M03 onwards. Each later origin adds one month, up to data
through 2025:M12 (83 origins). Every origin produces a 360-month predictive
density: one simulated future path per posterior draw, including the shocks.
Inflation: month-on-month = Δ log HICP × 100; year-on-year = 12-month log
difference × 100 (percent).

This is a pseudo out-of-sample exercise on the current data vintage. The
shadow rate and the seasonal adjustment use the full sample, and industrial
production is assumed known at the end of each month.

## Results (`forecast_bvar/results/`)

- `glp/`, `steady_state/`, each with:
  - `tables/` (LaTeX): RMSE, relative RMSE (random walk = 1), MAE and bias of
    y/y inflation at horizons 1, 3, 6, 12, 24 and 36 months; RMSE of m/m
    inflation; coverage of the 68% / 90% bands; the latest forecast (data to
    2025:M12) up to 360 months; model specifications and root diagnostics;
  - `figures/`: fan charts of the latest forecast (360 months and first 5 years),
    recursive forecast paths, h-step forecasts vs realised inflation, RMSE by
    horizon;
  - `forecast_evaluation.csv`.
- `estimation/`: the GLP hyperparameters at every origin (figure) and at
  selected origins (table); the posterior steady state (long-run inflation, IP
  growth, policy rate).
- `comparison/`: relative RMSE of both models side by side and the latest
  forecast of both models in one chart.
- `data/`: forecasts of every specification, model and origin (quantiles
  5/16/50/84/95 and mean per horizon), estimation diagnostics,
  hyperparameters, steady-state posteriors, realised inflation. The two large
  forecast files are not kept in git; a full run recreates them.

The LaTeX tables need the packages in `results/latex_preamble.tex` of the main
project.

## Options

```
--horizon=360  --start=2019-03      first forecast month
--ndraws=4000  --ss-burnin=2000  --ss-thin=2  --seed=20190301
--ss-inflation=2  --ss-inflation-sd=0.25  --ss-ip-growth=0.5  --ss-ip-growth-sd=1
--ss-rate=2  --ss-rate-sd=0.75  --ss-oil=70  --ss-oil-sd=50
--cores=N   --formats=png,pdf
```

## References

Doan, Litterman & Sims (1984), *Econometric Reviews*; Sims (1993), in *Business
Cycles, Indicators and Forecasting*; Kadiyala & Karlsson (1997), *Journal of
Applied Econometrics*; Villani (2009), *Journal of Applied Econometrics*;
Giannone, Lenza & Primiceri (2015), *Review of Economics and Statistics*;
Lenza & Primiceri (2022), *Journal of Applied Econometrics*.

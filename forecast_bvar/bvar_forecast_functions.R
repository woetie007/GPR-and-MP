###############################################################################
# bvar_forecast_functions.R
#
# (A) GLP-BVAR: conjugate Normal-inverse-Wishart Minnesota prior with
#     - sum-of-coefficients (SOC) and dummy-initial-observation (DIO) priors
#       (Doan, Litterman & Sims 1984; Sims 1993),
#     - hyperparameters lambda, mu, delta set to their posterior mode given the
#       closed-form marginal likelihood and Gamma hyperpriors
#       (Giannone, Lenza & Primiceri 2015, "GLP"),
#     - COVID-19 volatility scaling s0, s1, s2 (Mar-May 2020) decaying at rate
#       rho afterwards, estimated jointly (Lenza & Primiceri 2022).
# (B) Steady-state BVAR (Villani 2009): y_t = Psi d_t + u_t, VAR(p) on u_t,
#     informative prior on the steady state Psi (constant, plus a linear trend
#     for trending log-level variables). The Minnesota tightness and the COVID
#     scaling are taken from the GLP fit (A) at the same forecast origin.
#
# Minnesota prior (both models), Kadiyala-Karlsson / GLP form:
#   Sigma ~ IW(diag(psi), N + 2), psi_j = AR(1) residual variance of variable j
#   B | Sigma ~ MN(b, Sigma, Omega), Omega for lag l of variable j:
#   lambda^2 / (l^2 psi_j), so that sd(B[l, j -> i]) ~ lambda sigma_i / (l sigma_j)
#   prior mean b: own first lag = prior_mean[i]; constant: variance 1e6.
###############################################################################

lmvgamma <- function(x, N) N * (N - 1) / 4 * log(pi) + sum(lgamma(x + (1 - (1:N)) / 2))
logdet   <- function(A) 2 * sum(log(diag(chol(A))))

# Gamma(shape, scale) with given mode and standard deviation
gamma_from_mode_sd <- function(mode, sd) {
  scale <- (-mode + sqrt(mode^2 + 4 * sd^2)) / 2
  c(shape = 1 + mode / scale, scale = scale)
}
# Beta(a, b) with given mode and standard deviation
beta_from_mode_sd <- function(mode, sd) {
  f <- function(a) {
    b <- (a - 1) / mode - a + 2
    a * b / ((a + b)^2 * (a + b + 1)) - sd^2
  }
  a <- uniroot(f, c(1 + 1e-6, 200))$root
  c(a = a, b = (a - 1) / mode - a + 2)
}
HYPERPRIOR <- list(
  lambda = gamma_from_mode_sd(0.2, 0.4),   # GLP
  mu     = gamma_from_mode_sd(1, 1),       # GLP (sum of coefficients)
  delta  = gamma_from_mode_sd(1, 1),       # GLP (dummy initial observation)
  rho    = beta_from_mode_sd(0.8, 0.2)     # Lenza-Primiceri (decay of the COVID scaling)
)                                          # s0, s1, s2 ~ Pareto(1, 1)  (Lenza-Primiceri)

#------------------------------------------------------------------------------
# Helpers
#------------------------------------------------------------------------------
# Regressor matrix of lags (optionally with a leading constant)
lag_matrix <- function(Y, p, const = TRUE) {
  T_full <- nrow(Y)
  X <- do.call(cbind, lapply(1:p, function(l) Y[(p + 1 - l):(T_full - l), , drop = FALSE]))
  if (const) X <- cbind(1, X)
  X
}

# AR(1) residual variances (prior scale psi)
ar1_var <- function(Y, p) {
  sapply(seq_len(ncol(Y)), function(n) {
    y <- Y[(p + 1):nrow(Y), n]
    x <- cbind(1, Y[p:(nrow(Y) - 1), n])
    e <- y - x %*% solve(crossprod(x), crossprod(x, y))
    sum(e^2) / (length(y) - 2)
  })
}

# Minnesota prior mean (K x N) and prior variance vector Omega (length K)
minnesota_prior <- function(N, p, lambda, psi, prior_mean, const = TRUE) {
  omega <- lambda^2 / (rep((1:p)^2, each = N) * rep(psi, times = p))
  b <- matrix(0, N * p, N)
  for (n in 1:N) b[n, n] <- prior_mean[n]
  if (const) { omega <- c(1e6, omega); b <- rbind(0, b) }
  list(b = b, omega = omega)
}

# COVID scale factor for every date: s0, s1, s2 in Mar/Apr/May 2020, then
# 1 + (s_last - 1) * rho^(months after the last spike month)
covid_scale <- function(dates, s, rho, start = as.Date("2020-03-01")) {
  out <- rep(1, length(dates))
  if (length(s) == 0) return(out)
  m <- (as.integer(format(dates, "%Y")) - 2020) * 12 + as.integer(format(dates, "%m")) - 3
  for (k in seq_along(s)) out[m == k - 1] <- s[k]
  if (length(s) < 3) for (k in (length(s) + 1):3) out[m == k - 1] <- s[length(s)]
  after <- m > 2
  out[after] <- 1 + (s[length(s)] - 1) * rho^(m[after] - 2)
  out
}

# SOC and DIO dummy observations (GLP)
glp_dummies <- function(Y, p, mu, delta, soc_vars, const = TRUE) {
  N <- ncol(Y)
  y0 <- colMeans(Y[1:p, , drop = FALSE])
  Yd <- NULL; Xd <- NULL
  if (length(soc_vars) && is.finite(mu)) {
    Ysoc <- diag(y0 / mu, N)[soc_vars, , drop = FALSE]
    Xsoc <- do.call(cbind, rep(list(Ysoc), p))
    if (const) Xsoc <- cbind(0, Xsoc)
    Yd <- rbind(Yd, Ysoc); Xd <- rbind(Xd, Xsoc)
  }
  if (is.finite(delta)) {
    Ydio <- matrix(y0 / delta, 1)
    Xdio <- matrix(c(if (const) 1 / delta, rep(y0 / delta, p)), 1)
    Yd <- rbind(Yd, Ydio); Xd <- rbind(Xd, Xdio)
  }
  list(Y = Yd, X = Xd)
}

# Posterior moments of the conjugate NIW model Y = X B + E
niw_posterior <- function(Y, X, b, omega, S0, d) {
  A <- crossprod(X); diag(A) <- diag(A) + 1 / omega
  C <- chol(A)
  B <- backsolve(C, backsolve(C, crossprod(X, Y) + b / omega, transpose = TRUE))
  E <- Y - X %*% B
  S <- S0 + crossprod(E) + crossprod((B - b) / sqrt(omega))
  list(B = B, C = C, S = S, df = d + nrow(Y), A = A)
}

# Log marginal likelihood of the conjugate NIW model
niw_logml <- function(Y, X, b, omega, S0, d) {
  post <- niw_posterior(Y, X, b, omega, S0, d)
  T_n <- nrow(Y); N <- ncol(Y)
  -T_n * N / 2 * log(pi) + lmvgamma((d + T_n) / 2, N) - lmvgamma(d / 2, N) -
    N / 2 * (sum(log(omega)) + 2 * sum(log(diag(post$C)))) +
    d / 2 * logdet(S0) - (d + T_n) / 2 * logdet(post$S)
}

#------------------------------------------------------------------------------
# (A) GLP-BVAR
#------------------------------------------------------------------------------
# Log posterior of the hyperparameters (marginal likelihood + hyperpriors)
glp_logpost <- function(theta, Y, X, Y_init, dates_eff, p, psi, prior_mean, soc_vars,
                        n_covid, rho_free) {
  N <- ncol(Y)
  lambda <- theta[["lambda"]]; mu <- theta[["mu"]]; delta <- theta[["delta"]]
  s   <- if (n_covid > 0) theta[paste0("s", seq_len(n_covid) - 1)] else numeric(0)
  rho <- if (rho_free) theta[["rho"]] else 0.8
  pr <- minnesota_prior(N, p, lambda, psi, prior_mean, const = TRUE)
  S0 <- diag(psi, N); d <- N + 2

  sc <- covid_scale(dates_eff, s, rho)
  Yw <- Y / sc; Xw <- X / sc
  dum <- glp_dummies(Y_init, p, mu, delta, soc_vars)
  lml <- niw_logml(rbind(Yw, dum$Y), rbind(Xw, dum$X), pr$b, pr$omega, S0, d) -
         niw_logml(dum$Y, dum$X, pr$b, pr$omega, S0, d) - N * sum(log(sc))

  hp <- HYPERPRIOR
  lprior <- dgamma(lambda, hp$lambda[["shape"]], scale = hp$lambda[["scale"]], log = TRUE) +
            dgamma(mu,     hp$mu[["shape"]],     scale = hp$mu[["scale"]],     log = TRUE) +
            dgamma(delta,  hp$delta[["shape"]],  scale = hp$delta[["scale"]],  log = TRUE) +
            sum(-2 * log(s))
  if (rho_free) lprior <- lprior + dbeta(rho, hp$rho[["a"]], hp$rho[["b"]], log = TRUE)
  lml + lprior
}

# Fit: hyperparameters at the posterior mode, then posterior moments
fit_glp <- function(Y_full, dates, p, prior_mean, soc_vars) {
  N <- ncol(Y_full)
  Y <- Y_full[(p + 1):nrow(Y_full), , drop = FALSE]
  X <- lag_matrix(Y_full, p, const = TRUE)
  dates_eff <- dates[(p + 1):length(dates)]
  psi <- ar1_var(Y_full, p)

  covid_months <- seq(as.Date("2020-03-01"), by = "month", length.out = 3)
  n_covid  <- sum(covid_months %in% dates_eff)
  rho_free <- any(dates_eff > covid_months[3])

  # optimise over transformed hyperparameters
  to_theta <- function(x) {
    th <- c(lambda = exp(x[1]), mu = exp(x[2]), delta = exp(x[3]))
    if (n_covid > 0) th <- c(th, setNames(1 + exp(x[3 + seq_len(n_covid)]), paste0("s", seq_len(n_covid) - 1)))
    if (rho_free) th <- c(th, rho = plogis(x[length(x)]))
    th
  }
  x0 <- c(log(0.2), log(1), log(1), rep(log(4), n_covid), if (rho_free) qlogis(0.8))
  lo <- c(log(1e-4), log(1e-4), log(1e-4), rep(-12, n_covid), if (rho_free) qlogis(0.01))
  hi <- c(log(5), log(50), log(50), rep(log(200), n_covid), if (rho_free) qlogis(0.99))
  obj <- function(x) {
    v <- tryCatch(glp_logpost(to_theta(x), Y, X, Y_full, dates_eff, p, psi, prior_mean,
                              soc_vars, n_covid, rho_free), error = function(e) -1e10)
    if (!is.finite(v)) -1e10 else -v
  }
  opt <- optim(x0, obj, method = "L-BFGS-B", lower = lo, upper = hi)
  theta <- to_theta(opt$par)

  s   <- if (n_covid > 0) theta[paste0("s", seq_len(n_covid) - 1)] else numeric(0)
  rho <- if (rho_free) theta[["rho"]] else 0.8
  sc  <- covid_scale(dates_eff, s, rho)
  pr  <- minnesota_prior(N, p, theta[["lambda"]], psi, prior_mean, const = TRUE)
  dum <- glp_dummies(Y_full, p, theta[["mu"]], theta[["delta"]], soc_vars)
  post <- niw_posterior(rbind(Y / sc, dum$Y), rbind(X / sc, dum$X), pr$b, pr$omega,
                        diag(psi, N), N + 2)
  list(post = post, theta = theta, s = s, rho = rho, psi = psi, p = p, N = N,
       logpost = -opt$value, converged = opt$convergence == 0, const = TRUE)
}

# Draws from the NIW posterior: beta (K x N x nd), sigma (N x N x nd)
draw_niw <- function(post, nd) {
  K <- nrow(post$B); N <- ncol(post$B)
  Ls <- t(chol(post$S))
  beta <- array(NA_real_, c(K, N, nd)); sigma <- array(NA_real_, c(N, N, nd))
  for (i in 1:nd) {
    Z <- matrix(rnorm(post$df * N), post$df, N)
    Sg <- Ls %*% solve(crossprod(Z), t(Ls))
    Sg <- (Sg + t(Sg)) / 2
    sigma[, , i] <- Sg
    beta[, , i] <- post$B + backsolve(post$C, matrix(rnorm(K * N), K, N)) %*% chol(Sg)
  }
  list(beta = beta, sigma = sigma)
}

#------------------------------------------------------------------------------
# (B) Steady-state BVAR (Villani 2009), Gibbs sampler
#   trend_vars: variables whose steady state has a linear trend (log levels)
#   ss_mean, ss_sd: prior for Psi0 (length N) and for the trend slopes
#   (length(trend_vars)); time index t = 1, ..., T over the estimation sample
#------------------------------------------------------------------------------
fit_steady_state <- function(Y_full, dates, p, prior_mean, lambda, psi, s, rho,
                             trend_vars, ss_mean, ss_sd, ndraws, burnin, thin) {
  N <- ncol(Y_full); T_full <- nrow(Y_full); K <- N * p
  tt <- seq_len(T_full)
  eff <- (p + 1):T_full
  a_t <- 1 / covid_scale(dates[eff], s, rho)^2          # COVID weights
  sc  <- sqrt(1 / a_t)
  pr  <- minnesota_prior(N, p, lambda, psi, prior_mean, const = FALSE)
  S0  <- diag(psi, N); d <- N + 2
  q1  <- length(trend_vars)
  Sel <- diag(N)[, trend_vars, drop = FALSE]             # N x q1
  prec0 <- 1 / ss_sd^2

  Xy <- lag_matrix(Y_full, p, const = FALSE)             # lags of the raw data
  Yeff <- Y_full[eff, , drop = FALSE]
  Sa <- sum(a_t); Sat <- sum(a_t * tt[eff]); Satt <- sum(a_t * tt[eff]^2)

  theta <- ss_mean
  n_total <- burnin + ndraws * thin
  beta  <- array(NA_real_, c(K, N, ndraws)); sigma <- array(NA_real_, c(N, N, ndraws))
  psi_draws <- matrix(NA_real_, ndraws, N + q1)
  saved <- 0
  for (it in 1:n_total) {
    # (A, Sigma) | Psi : conjugate NIW on the de-meaned (de-trended) data
    Psi0 <- theta[1:N]; Psi1 <- as.vector(Sel %*% theta[N + seq_len(q1)])
    Z <- Y_full - outer(rep(1, T_full), Psi0) - outer(tt, Psi1)
    post <- niw_posterior(Z[eff, , drop = FALSE] / sc, lag_matrix(Z, p, FALSE) / sc,
                          pr$b, pr$omega, S0, d)
    dr <- draw_niw(post, 1)
    A <- dr$beta[, , 1]; Sg <- dr$sigma[, , 1]

    # Psi | A, Sigma : y_t - sum Phi_l y_{t-l} = M Psi0 + (t M + L) Psi1 + e_t
    Phi <- lapply(1:p, function(l) t(A[((l - 1) * N + 1):(l * N), , drop = FALSE]))
    M <- diag(N) - Reduce(`+`, Phi)
    L <- Reduce(`+`, lapply(1:p, function(l) l * Phi[[l]]))
    G0 <- cbind(M, L %*% Sel); G1 <- cbind(matrix(0, N, N), M %*% Sel)
    W  <- Yeff - Xy %*% A
    Si <- chol2inv(chol(Sg))
    P  <- diag(prec0, length(theta)) + Sa * t(G0) %*% Si %*% G0 +
          Sat * (t(G0) %*% Si %*% G1 + t(G1) %*% Si %*% G0) + Satt * t(G1) %*% Si %*% G1
    r  <- prec0 * ss_mean + t(G0) %*% Si %*% colSums(a_t * W) +
          t(G1) %*% Si %*% colSums(a_t * tt[eff] * W)
    Cp <- chol((P + t(P)) / 2)
    theta <- as.vector(backsolve(Cp, backsolve(Cp, r, transpose = TRUE) + rnorm(length(theta))))

    if (it > burnin && (it - burnin) %% thin == 0) {
      saved <- saved + 1
      beta[, , saved] <- A; sigma[, , saved] <- Sg; psi_draws[saved, ] <- theta
    }
  }
  colnames(psi_draws) <- c(paste0("Psi0_", seq_len(N)), if (q1) paste0("Psi1_", trend_vars))
  list(beta = beta, sigma = sigma, psi = psi_draws, p = p, N = N, const = FALSE,
       trend_vars = trend_vars, Sel = Sel, T_full = T_full)
}

#------------------------------------------------------------------------------
# Largest companion-matrix root per draw
#------------------------------------------------------------------------------
max_root <- function(beta, N, p, const) {
  apply(beta, 3, function(B) {
    if (const) B <- B[-1, , drop = FALSE]
    comp <- matrix(0, N * p, N * p)
    comp[1:N, ] <- t(B)
    if (p > 1) comp[(N + 1):(N * p), 1:(N * (p - 1))] <- diag(N * (p - 1))
    max(Mod(eigen(comp, only.values = TRUE)$values))
  })
}

#------------------------------------------------------------------------------
# Predictive simulation (vectorised over draws)
#   init: K x nd regressor matrix at the forecast origin
#   scale: shock scale factor for each forecast month (COVID decay)
#   Returns nd x H x N simulated paths
#------------------------------------------------------------------------------
simulate_var <- function(beta, sigma, init, H, scale = rep(1, H), const) {
  N <- dim(beta)[2]; nd <- dim(beta)[3]; K <- dim(beta)[1]
  L <- array(apply(sigma, 3, function(s) t(chol(s))), c(N, N, nd))
  X <- init
  paths <- array(NA_real_, c(nd, H, N))
  first_lag <- if (const) 2 else 1
  for (h in 1:H) {
    z <- matrix(rnorm(N * nd), N, nd)
    y_new <- matrix(0, N, nd)
    for (n in 1:N) {
      y_new[n, ] <- colSums(beta[, n, ] * X) + scale[h] * colSums(matrix(L[n, , ], N, nd) * z)
    }
    paths[, h, ] <- t(y_new)
    keep_old <- if (K - first_lag + 1 > N) X[first_lag:(K - N), , drop = FALSE] else NULL
    X <- rbind(if (const) 1, y_new, keep_old)
  }
  paths
}

# GLP: forecast from the last p observations
forecast_glp <- function(dr, Y_full, p, H, scale) {
  N <- ncol(Y_full); nd <- dim(dr$beta)[3]
  x0 <- c(1, as.vector(t(Y_full[nrow(Y_full):(nrow(Y_full) - p + 1), , drop = FALSE])))
  simulate_var(dr$beta, dr$sigma, matrix(x0, length(x0), nd), H, scale, const = TRUE)
}

# Steady state: simulate deviations from Psi d_t and add the steady state back
forecast_ss <- function(fit, Y_full, H, scale) {
  N <- fit$N; p <- fit$p; nd <- dim(fit$beta)[3]; T_full <- fit$T_full
  Psi0 <- fit$psi[, 1:N, drop = FALSE]
  Psi1 <- matrix(0, nd, N)
  if (length(fit$trend_vars)) Psi1[, fit$trend_vars] <- fit$psi[, N + seq_along(fit$trend_vars)]
  # deviations at the last p dates, for every draw
  init <- matrix(NA_real_, N * p, nd)
  for (l in 1:p) {
    t_l <- T_full - l + 1
    dev <- matrix(Y_full[t_l, ], nd, N, byrow = TRUE) - Psi0 - Psi1 * t_l
    init[((l - 1) * N + 1):(l * N), ] <- t(dev)
  }
  u <- simulate_var(fit$beta, fit$sigma, init, H, scale, const = FALSE)
  for (h in 1:H) u[, h, ] <- u[, h, ] + Psi0 + Psi1 * (T_full + h)
  u
}

# Quantile summary over draws for an nd x H matrix
summarise_draws <- function(m, probs = c(0.05, 0.16, 0.5, 0.84, 0.95)) {
  q <- apply(m, 2, quantile, probs = probs, na.rm = TRUE)
  out <- data.frame(Horizon = seq_len(ncol(m)), Mean = colMeans(m, na.rm = TRUE), t(q))
  names(out)[3:(2 + length(probs))] <- paste0("Q", sprintf("%02d", round(100 * probs)))
  out
}

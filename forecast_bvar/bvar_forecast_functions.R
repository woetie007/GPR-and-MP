###############################################################################
# bvar_forecast_functions.R
# Standard BVAR(p) with an independent Normal-inverse-Wishart Minnesota prior,
# estimated by Gibbs sampling, and simulation of its predictive density.
#
# The prior is the one used in the project's BVARs (jk_replication_function.R):
#   - prior scale sigma_i from AR(1) regressions on the estimation sample
#   - coefficient on lag l of variable j in equation i has prior s.d.
#       lambda1 * l^(-lambda3) * sigma_j / sigma_i
#   - prior mean on the own first lag = prior_mean[i] (0 on everything else)
#   - diffuse prior on the constant (s.d. 1e5)
#   - Sigma ~ inverse-Wishart(N + 2, diag(sigma^2))
# There are no high-frequency surprises here, so no block exogeneity.
###############################################################################

#------------------------------------------------------------------------------
# Gibbs sampler
#   Y: T x N data matrix (estimation sample only)
#   Returns beta draws (K x N x ndraws, rows = constant, lag 1 vars, ..., lag p)
#   and sigma draws (N x N x ndraws)
#------------------------------------------------------------------------------
bvar_gibbs <- function(Y, p = 12, lambda1 = 0.2, lambda3 = 1, prior_mean,
                       ndraws = 4000, burnin = 4000, thin = 4) {
  Y <- as.matrix(Y)
  T_full <- nrow(Y)
  N <- ncol(Y)
  T_eff <- T_full - p
  K <- 1 + N * p

  Y_t <- Y[(p + 1):T_full, , drop = FALSE]
  X_t <- matrix(1, nrow = T_eff, ncol = 1)
  for (l in 1:p) X_t <- cbind(X_t, Y[(p + 1 - l):(T_full - l), , drop = FALSE])

  # Prior scale: AR(1) residual standard deviations
  sig <- numeric(N)
  for (n in 1:N) {
    y_n <- Y_t[, n]
    x_n <- cbind(1, Y[p:(T_full - 1), n])
    b_n <- solve(crossprod(x_n), crossprod(x_n, y_n))
    sig[n] <- sd(y_n - x_n %*% b_n)
  }

  # Minnesota prior variances (K x N) and prior mean
  lag_decay <- rep((1:p)^(-lambda3), each = N)
  sd_regr   <- rep(sig, times = p)
  Q0 <- sapply(1:N, function(i) c(1e5, lambda1 * lag_decay * sd_regr / sig[i]))^2
  q_inv <- 1 / as.vector(Q0)
  B0 <- matrix(0, K, N)
  for (n in 1:N) B0[1 + n, n] <- prior_mean[n]
  qinvB0 <- q_inv * as.vector(B0)

  # Inverse-Wishart prior for Sigma
  v_prior <- N + 2
  S_prior <- diag(sig^2 * (v_prior - N - 1), N)
  v_post  <- T_eff + v_prior

  XtX <- crossprod(X_t)
  XtY <- crossprod(X_t, Y_t)
  B <- B0
  beta_draws  <- array(NA_real_, c(K, N, ndraws))
  sigma_draws <- array(NA_real_, c(N, N, ndraws))
  n_total <- burnin + ndraws * thin
  saved <- 0

  for (it in 1:n_total) {
    # Sigma | B
    U <- Y_t - X_t %*% B
    S_post_chol <- t(chol(crossprod(U) + S_prior))
    Z <- matrix(rnorm(v_post * N), v_post, N)
    Sigma <- S_post_chol %*% solve(crossprod(Z)) %*% t(S_post_chol)

    # B | Sigma
    Sig_inv <- chol2inv(chol(Sigma))
    A <- kronecker(Sig_inv, XtX)
    diag(A) <- diag(A) + q_inv
    a <- qinvB0 + as.vector(XtY %*% Sig_inv)
    C <- chol(A)
    B <- matrix(backsolve(C, backsolve(C, a, transpose = TRUE) + rnorm(K * N)), K, N)

    if (it > burnin && (it - burnin) %% thin == 0) {
      saved <- saved + 1
      beta_draws[, , saved]  <- B
      sigma_draws[, , saved] <- Sigma
    }
  }
  list(beta = beta_draws, sigma = sigma_draws, p = p, N = N, prior_sigma = sig)
}

#------------------------------------------------------------------------------
# Largest eigenvalue modulus of the companion matrix for every draw
#------------------------------------------------------------------------------
max_root <- function(fit) {
  N <- fit$N; p <- fit$p
  apply(fit$beta, 3, function(B) {
    comp <- matrix(0, N * p, N * p)
    comp[1:N, ] <- t(B[-1, , drop = FALSE])
    if (p > 1) comp[(N + 1):(N * p), 1:(N * (p - 1))] <- diag(N * (p - 1))
    max(Mod(eigen(comp, only.values = TRUE)$values))
  })
}

#------------------------------------------------------------------------------
# Predictive density: simulate H steps ahead for every posterior draw
#   Y_hist: the estimation sample (last p rows are the initial conditions)
#   Returns an array ndraws x H x N of simulated paths
#   (vectorised over draws; one random shock path per draw)
#------------------------------------------------------------------------------
simulate_paths <- function(fit, Y_hist, H, keep = NULL) {
  N <- fit$N; p <- fit$p
  B <- fit$beta
  S <- fit$sigma
  if (!is.null(keep)) { B <- B[, , keep, drop = FALSE]; S <- S[, , keep, drop = FALSE] }
  nd <- dim(B)[3]
  K <- 1 + N * p

  # Lower Cholesky factor of Sigma for every draw (N x N x nd)
  L <- array(apply(S, 3, function(s) t(chol(s))), c(N, N, nd))

  # Regressor vector for every draw: [1, y_T, y_{T-1}, ..., y_{T-p+1}]
  Yh <- as.matrix(Y_hist)
  x0 <- c(1, as.vector(t(Yh[nrow(Yh):(nrow(Yh) - p + 1), , drop = FALSE])))
  X <- matrix(x0, nrow = K, ncol = nd)          # K x nd

  paths <- array(NA_real_, c(nd, H, N))
  for (h in 1:H) {
    z <- matrix(rnorm(N * nd), N, nd)           # N x nd standard normal shocks
    y_new <- matrix(0, N, nd)
    for (n in 1:N) {
      shock_n <- colSums(matrix(L[n, , ], N, nd) * z)   # sum_m L[n, m] z[m]
      y_new[n, ] <- colSums(B[, n, ] * X) + shock_n
    }
    paths[, h, ] <- t(y_new)
    # shift the lags: new obs first, drop the oldest
    X <- rbind(1, y_new, X[2:(1 + N * (p - 1)), , drop = FALSE])
  }
  paths
}

# Quantile summary over draws for an nd x H matrix
summarise_draws <- function(m, probs = c(0.05, 0.16, 0.5, 0.84, 0.95)) {
  q <- apply(m, 2, quantile, probs = probs, na.rm = TRUE)
  out <- data.frame(Horizon = seq_len(ncol(m)), Mean = colMeans(m, na.rm = TRUE), t(q))
  names(out)[3:(2 + length(probs))] <- paste0("Q", sprintf("%02d", round(100 * probs)))
  out
}

# functions.R: every function the analysis uses.
#
#   Sections 1-6: penalized GEE (PGEE), written to follow Wang, Zhou and Qu (2012),
#     "Penalized generalized estimating equations for high-dimensional longitudinal data
#     analysis", Biometrics 68, 353-360. Each step names the part of the paper it implements.
#   Section 7: the steps run on one data set (GEE, CV, PGEE, stability), used by run.R.
#
# Sourcing this file only defines functions; it runs nothing.
#
# Usage:
#   source("analysis/functions.R")
#   fit <- pgee_v2(X, y, id, family = "gaussian", corstr = "exchangeable", lambda = 0.1)
#   cv  <- cv_pgee_v2(X, y, id, lambdas = seq(0.02, 0.5, length.out = 10), K = 4,
#                     family = "gaussian", corstr = "exchangeable")
#
# X: N x p matrix of covariates (one row per observation), y: length-N response,
# id: length-N cluster label. Rows of the same cluster are kept in their given order
# (the order matters only for AR(1)).


# --- 1. SCAD penalty derivative (Section 3.1) ------------------------------------------
# q_lambda(theta) = lambda * { I(theta <= lambda) + (a*lambda - theta)_+ / ((a - 1)*lambda) * I(theta > lambda) },
# for theta >= 0, with a = 3.7 as suggested by Fan and Li (2001).
scad_q <- function(theta, lambda, a = 3.7) {
  ifelse(theta <= lambda, lambda, pmax(a * lambda - theta, 0) / (a - 1))
}


# --- 2. Canonical exponential family (Section 2.1) ---------------------------------------
# mu_ij = a'(theta_ij), sigma^2_ij = a''(theta_ij), theta_ij = X_ij' beta. The paper takes phi = 1.
family_fns <- function(family) {
  switch(family,
    gaussian = list(mean = function(eta) eta,      variance = function(mu) rep(1, length(mu))),
    binomial = list(mean = function(eta) plogis(eta), variance = function(mu) mu * (1 - mu)),
    poisson  = list(mean = function(eta) exp(eta), variance = function(mu) mu),
    stop("family must be gaussian, binomial or poisson"))
}


# --- 3. Working correlation (Sections 2.1 and 3.2) ---------------------------------------
# R_i is m_i x m_i: "we vary the dimension of A_i and replace R by R_i" for unequal m_i.
working_cor <- function(m, corstr, tau) {
  switch(corstr,
    independence = diag(m),
    exchangeable = { R <- matrix(tau, m, m); diag(R) <- 1; R },
    ar1          = tau^abs(outer(1:m, 1:m, "-")),
    stop("corstr must be independence, exchangeable or ar1"))
}

# Right-multiplication by R_i^{-1}, as a function B -> B R_i^{-1}. Same result as
# B %*% solve(working_cor(m, corstr, tau)), but for independence (R_i^{-1} = I) and
# exchangeable (R_i^{-1} = (I - c 11') / (1 - tau), c = tau / (1 + (m - 1) tau)) it avoids
# building an m_i x m_i matrix, which matters for clusters of hundreds of plays.
rinv_multiplier <- function(m, corstr, tau) {
  switch(corstr,
    independence = function(B) B,
    exchangeable = { c <- tau / (1 + (m - 1) * tau); function(B) (B - c * rowSums(B)) / (1 - tau) },
    { Rinv <- solve(working_cor(m, corstr, tau)); function(B) B %*% Rinv })
}

# Residual-based moment estimator of the correlation parameter tau (Section 2.2),
# from standardized (Pearson) residuals r_ij = (y_ij - mu_ij) / sigma_ij.
estimate_tau <- function(r, id, corstr, p) {
  if (corstr == "independence") return(0)
  phi <- sum(r^2) / (length(r) - p)                     # scale, used only to standardize
  rs <- split(r, id)
  if (corstr == "exchangeable") {
    # average of r_ij * r_ik over all pairs j < k within a cluster
    pair_sum <- sum(sapply(rs, function(x) (sum(x)^2 - sum(x^2)) / 2))
    n_pairs  <- sum(sapply(rs, function(x) length(x) * (length(x) - 1) / 2))
    return(pair_sum / (n_pairs * phi))
  }
  # ar1: average of r_ij * r_i,j+1 over adjacent pairs
  lag_sum <- sum(sapply(rs, function(x) if (length(x) > 1) sum(x[-1] * x[-length(x)]) else 0))
  n_lag   <- sum(sapply(rs, function(x) length(x) - 1))
  lag_sum / (n_lag * phi)
}


# --- 4. GEE quantities at beta (equation (4), Section 3.2, sandwich formula in Section 4) ---
#   S(beta) = sum_i X_i' A_i^{1/2} R_i^{-1} A_i^{-1/2} (Y_i - mu_i)     estimating function
#   H(beta) = sum_i X_i' A_i^{1/2} R_i^{-1} A_i^{1/2} X_i                its Newton-Raphson derivative
#   M(beta) = sum_i X_i' A_i^{1/2} R_i^{-1} e_i e_i' R_i^{-1} A_i^{1/2} X_i,  e_i = A_i^{-1/2}(Y_i - mu_i)
# The paper writes S_n with a factor n^{-1} in (4) but uses the plain sum in the algorithm,
# alongside H_n (a plain sum) and n * E_n; the sums are used here.
#
# Beyond the paper: optional cluster weights w_i (e.g. proportional to 1/m_i for the
# cluster-weighted GEE of Williamson, Datta and Satten 2003, which gives every cluster the
# same total weight). Then S = sum_i w_i S_i, H = sum_i w_i H_i, M = sum_i w_i^2 M_i.
# With w_i = 1 (the default) these are the paper's quantities.
gee_quantities <- function(beta, Xs, ys, rinv_mult, fam, w = rep(1, length(Xs))) {
  p <- length(beta)
  S <- rep(0, p); H <- matrix(0, p, p); M <- matrix(0, p, p)
  for (i in seq_along(Xs)) {
    X_i  <- Xs[[i]]
    mu_i <- fam$mean(drop(X_i %*% beta))
    A_half <- sqrt(fam$variance(mu_i))                 # diagonal of A_i^{1/2}
    e_i  <- (ys[[i]] - mu_i) / A_half                  # A_i^{-1/2} (Y_i - mu_i)
    B_i  <- rinv_mult[[i]](t(X_i * A_half))            # X_i' A_i^{1/2} R_i^{-1}   (p x m_i)
    s_i  <- drop(B_i %*% e_i)                          # cluster i's contribution to S
    S <- S + w[i] * s_i
    H <- H + w[i] * B_i %*% (X_i * A_half)
    M <- M + w[i]^2 * tcrossprod(s_i)
  }
  list(S = S, H = H, M = M)
}


# --- 5. Penalized GEE (Section 3.2) -------------------------------------------------------
# Iteration (minorization-maximization combined with Newton-Raphson):
#   beta^k = beta^{k-1} + [H(beta^{k-1}) + n E(beta^{k-1})]^{-1} [S(beta^{k-1}) - n E(beta^{k-1}) beta^{k-1}]
#   E(beta) = diag( q_lambda(|beta_j|+) / (eps + |beta_j|) ),  eps = 1e-6
# n is the number of clusters. As in the paper: start at beta^0 = 0, run 30 iterations,
# check the criterion sum_j |beta_j^{k+1} - beta_j^k| < 1e-4, and set coefficients with
# magnitude below 1e-3 to zero at the end.
#
# Arguments beyond the paper: an unpenalized intercept is added by default,
# `unpenalized` names columns of X to leave unpenalized (E_jj = 0), and `tau` fixes the
# working correlation parameter instead of estimating it (useful for checking against other software).
# `weights` (one per observation, constant within a cluster, e.g. 1 / m_i) turns on cluster
# weighting; they are rescaled to sum to the number of observations, so the penalty n * E
# acts on the same scale as without weights.
pgee_v2 <- function(X, y, id, family = "gaussian", corstr = "independence", lambda,
                    intercept = TRUE, unpenalized = NULL, beta_init = NULL, tau = NULL,
                    weights = NULL, eps = 1e-6, iterations = 30, tol = 1e-4, zero_cut = 1e-3) {
  fam <- family_fns(family)
  X <- as.matrix(X)
  if (is.null(colnames(X))) colnames(X) <- paste0("x", seq_len(ncol(X)))
  if (intercept) X <- cbind("(Intercept)" = 1, X)
  p <- ncol(X)
  penalized <- !(colnames(X) %in% c("(Intercept)", unpenalized))

  # Split the data by cluster, keeping each cluster's rows in their original order.
  rows <- split(seq_along(y), factor(id, levels = unique(id)))
  Xs <- lapply(rows, function(r) X[r, , drop = FALSE])
  ys <- lapply(rows, function(r) y[r])
  n  <- length(rows)                                   # number of clusters
  if (is.null(weights)) weights <- rep(1, length(y))
  weights <- weights * length(y) / sum(weights)
  w <- sapply(rows, function(r) weights[r[1]])         # one weight per cluster

  # Working correlation (Section 2.2): tau is estimated once, from the residuals of the
  # initial independence GEE estimator (an ordinary GLM fit), then held fixed.
  init <- suppressWarnings(glm.fit(X, y, weights = weights,
                  family = switch(family, gaussian = gaussian(), binomial = binomial(), poisson = poisson())))
  mu0  <- init$fitted.values
  r0   <- (y - mu0) / sqrt(fam$variance(mu0))
  if (is.null(tau)) tau <- estimate_tau(r0, id, corstr, p)
  rinv_mult <- lapply(rows, function(r) rinv_multiplier(length(r), corstr, tau))

  # MM-Newton-Raphson iterations from beta^0 = 0.
  beta <- if (is.null(beta_init)) rep(0, p) else beta_init
  for (k in seq_len(iterations)) {
    g <- gee_quantities(beta, Xs, ys, rinv_mult, fam, w)
    E <- diag(ifelse(penalized, scad_q(abs(beta), lambda) / (eps + abs(beta)), 0), p)
    beta_new <- drop(beta + solve(g$H + n * E, g$S - n * E %*% beta))
    change <- sum(abs(beta_new - beta))
    beta <- beta_new
  }
  converged <- change < tol

  # Coefficients below the cut-off are considered zero (Section 5).
  if (lambda > 0) beta[penalized & abs(beta) < zero_cut] <- 0     # not for plain GEE (lambda = 0)
  names(beta) <- colnames(X)
  selected <- beta != 0

  # Sandwich covariance (Section 4): [H + nE]^{-1} M [H + nE]^{-1}, evaluated at the estimate.
  # Reported only for the coefficients kept in the model.
  g <- gee_quantities(beta, Xs, ys, rinv_mult, fam, w)
  E <- diag(ifelse(penalized, scad_q(abs(beta), lambda) / (eps + abs(beta)), 0), p)
  bread <- solve(g$H + n * E)
  V  <- bread %*% g$M %*% bread
  se <- ifelse(selected, sqrt(diag(V)), NA)
  names(se) <- colnames(X)

  list(coefficients = beta, se = se, selected = selected, lambda = lambda, tau = tau,
       family = family, corstr = corstr, converged = converged, last_change = change)
}


# --- 6. Choosing lambda by cross-validation (Section 3.2) ---------------------------------
# "We randomly split the data into several nonoverlapping subsets of approximately equal
# size. We remove one subset and fit the model to the remaining data, and estimate the
# prediction error (the loss function is the negative log likelihood under working
# independence assumption) from the removed observations. ... the best tuning parameter is
# selected by minimizing the aggregated estimated prediction error over a fine grid."
# The subsets here are made of whole clusters, so held-out observations come from clusters
# not used in fitting.
neg_loglik <- function(y, mu, family, w = rep(1, length(y))) {
  switch(family,
    gaussian = sum(w * (y - mu)^2) / 2,
    binomial = -sum(w * (y * log(mu) + (1 - y) * log(1 - mu))),
    poisson  = -sum(w * (y * log(pmax(mu, 1e-12)) - mu)))
}

predict_pgee_v2 <- function(fit, X) {
  X <- as.matrix(X)
  if ("(Intercept)" %in% names(fit$coefficients)) X <- cbind(1, X)
  family_fns(fit$family)$mean(drop(X %*% fit$coefficients))
}

#
# Beyond the paper, the one-standard-error rule (Hastie, Tibshirani and Friedman, Elements
# of Statistical Learning, Section 7.10): take the largest lambda (the sparsest model) whose
# CV error is within one standard error of the minimum. The standard error is computed
# from the K fold-level errors, each expressed per held-out observation so that folds of
# different sizes are comparable.
# With `weights`, the held-out loss is weighted the same way as the fit.
cv_pgee_v2 <- function(X, y, id, lambdas, K = 4, weights = NULL, ...) {
  if (is.null(weights)) weights <- rep(1, length(y))
  lambdas <- sort(lambdas)                              # increasing: larger lambda = sparser
  clusters <- unique(id)
  fold_of_cluster <- sample(rep_len(seq_len(K), length(clusters)))
  fold <- fold_of_cluster[match(id, clusters)]
  fold_error <- matrix(NA, K, length(lambdas))          # fold x lambda, summed loss on held-out data
  for (k in seq_len(K)) {
    train <- fold != k
    for (j in seq_along(lambdas)) {
      fit <- pgee_v2(X[train, , drop = FALSE], y[train], id[train], lambda = lambdas[j],
                     weights = weights[train], ...)
      mu  <- predict_pgee_v2(fit, X[!train, , drop = FALSE])
      fold_error[k, j] <- neg_loglik(y[!train], mu, fit$family, weights[!train])
    }
  }
  # Paper's criterion: aggregated error (here per observation, which has the same minimizer).
  cv_error <- colSums(fold_error) / sum(weights)
  j_best <- which.min(cv_error)

  # One-standard-error rule.
  n_heldout <- sapply(seq_len(K), function(k) sum(weights[fold == k]))   # (weighted) held-out size
  per_obs   <- fold_error / n_heldout                   # fold-level error per observation
  cv_se     <- apply(per_obs, 2, sd) / sqrt(K)
  j_1se     <- max(which(cv_error <= cv_error[j_best] + cv_se[j_best]))

  list(lambdas = lambdas, cv_error = cv_error, cv_se = cv_se,
       lambda_best = lambdas[j_best], lambda_1se = lambdas[j_1se])
}


# --- 7. One data set: GEE, CV, PGEE and stability ------------------------------------------

# Lambda grid from the data: lambda_max is where every penalized coefficient is zero
# (|score_j| / n at the intercept-only fit), then n_lambda values down to ratio * lambda_max.
lambda_grid <- function(X, y, id, n_lambda, ratio, weights = rep(1, length(y))) {
  w  <- weights * length(y) / sum(weights)
  mu <- sum(w * y) / sum(w)
  lambda_max <- max(abs(crossprod(X, w * (y - mu)))) / length(unique(id))
  lambda_max * exp(seq(0, log(ratio), length.out = n_lambda))
}

# For one analysis set S (from data.R) and one working correlation:
#   GEE (lambda = 0) with robust z-values; K-fold CV over players; PGEE at the CV minimum and
#   with the one-SE rule; stability = share of B half-samples of players in which PGEE
#   (one-SE lambda) keeps each covariate.
# Returns one row per penalized covariate.
analyze_set <- function(S, corstr, K = 5, B = 50, n_lambda = 15, iterations = 50) {
  X <- as.matrix(S$d[, c(S$unpen, S$pen)]); y <- S$d$y; id <- S$d$id; pen <- S$pen
  fit <- function(Xf, yf, idf, lambda) pgee_v2(Xf, yf, idf, family = S$family, corstr = corstr,
                                               lambda = lambda, unpenalized = S$unpen, iterations = iterations)
  t0 <- Sys.time()
  g0 <- fit(X, y, id, 0)
  lambdas <- lambda_grid(X[, pen], y, id, n_lambda, ratio = 0.001)
  cv <- cv_pgee_v2(X, y, id, lambdas, K = K, family = S$family, corstr = corstr,
                   unpenalized = S$unpen, iterations = iterations)
  f_min <- fit(X, y, id, cv$lambda_best)
  f_1se <- fit(X, y, id, cv$lambda_1se)
  players <- unique(id); kept <- setNames(numeric(length(pen)), pen)
  for (b in seq_len(B)) {
    half <- id %in% sample(players, length(players) %/% 2)
    kept <- kept + fit(X[half, ], y[half], id[half], cv$lambda_1se)$selected[pen]
  }
  cat(sprintf("%s: tau = %.3f; lambda min %.4f / 1se %.4f; converged: %s; %.1f min\n", corstr, g0$tau,
              cv$lambda_best, cv$lambda_1se, all(g0$converged, f_min$converged, f_1se$converged),
              as.numeric(Sys.time() - t0, units = "mins")))
  data.frame(gee = g0$coefficients[pen], gee_z = (g0$coefficients / g0$se)[pen],
             pgee_min = f_min$coefficients[pen], pgee_1se = f_1se$coefficients[pen],
             stab = kept / B, row.names = NULL)
}

# pgee_v2.R: penalized GEE, written to follow Wang, Zhou and Qu (2012),
# "Penalized generalized estimating equations for high-dimensional longitudinal data
# analysis", Biometrics 68, 353-360. Each step names the part of the paper it implements.
#
# Written for readability, not speed: it builds each cluster's m_i x m_i working
# correlation matrix explicitly, as the paper's formulas do. For a faster version of
# the same method see pgee_fast.R.
#
# Usage:
#   source("analysis/pgee_v2.R")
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
gee_quantities <- function(beta, Xs, ys, Rinvs, fam) {
  p <- length(beta)
  S <- rep(0, p); H <- matrix(0, p, p); M <- matrix(0, p, p)
  for (i in seq_along(Xs)) {
    X_i  <- Xs[[i]]
    mu_i <- fam$mean(drop(X_i %*% beta))
    A_half <- sqrt(fam$variance(mu_i))                 # diagonal of A_i^{1/2}
    e_i  <- (ys[[i]] - mu_i) / A_half                  # A_i^{-1/2} (Y_i - mu_i)
    B_i  <- t(X_i * A_half) %*% Rinvs[[i]]             # X_i' A_i^{1/2} R_i^{-1}   (p x m_i)
    s_i  <- drop(B_i %*% e_i)                          # cluster i's contribution to S
    S <- S + s_i
    H <- H + B_i %*% (X_i * A_half)
    M <- M + tcrossprod(s_i)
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
pgee_v2 <- function(X, y, id, family = "gaussian", corstr = "independence", lambda,
                    intercept = TRUE, unpenalized = NULL, beta_init = NULL, tau = NULL,
                    eps = 1e-6, iterations = 30, tol = 1e-4, zero_cut = 1e-3) {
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

  # Working correlation (Section 2.2): tau is estimated once, from the residuals of the
  # initial independence GEE estimator (an ordinary GLM fit), then held fixed.
  init <- glm.fit(X, y, family = switch(family, gaussian = gaussian(), binomial = binomial(), poisson = poisson()))
  mu0  <- init$fitted.values
  r0   <- (y - mu0) / sqrt(fam$variance(mu0))
  if (is.null(tau)) tau <- estimate_tau(r0, id, corstr, p)
  Rinvs <- lapply(rows, function(r) solve(working_cor(length(r), corstr, tau)))

  # MM-Newton-Raphson iterations from beta^0 = 0.
  beta <- if (is.null(beta_init)) rep(0, p) else beta_init
  for (k in seq_len(iterations)) {
    g <- gee_quantities(beta, Xs, ys, Rinvs, fam)
    E <- diag(ifelse(penalized, scad_q(abs(beta), lambda) / (eps + abs(beta)), 0), p)
    beta_new <- drop(beta + solve(g$H + n * E, g$S - n * E %*% beta))
    change <- sum(abs(beta_new - beta))
    beta <- beta_new
  }
  converged <- change < tol

  # Coefficients below the cut-off are considered zero (Section 5).
  beta[penalized & abs(beta) < zero_cut] <- 0
  names(beta) <- colnames(X)
  selected <- beta != 0

  # Sandwich covariance (Section 4): [H + nE]^{-1} M [H + nE]^{-1}, evaluated at the estimate.
  # Reported only for the coefficients kept in the model.
  g <- gee_quantities(beta, Xs, ys, Rinvs, fam)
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
neg_loglik <- function(y, mu, family) {
  switch(family,
    gaussian = sum((y - mu)^2) / 2,
    binomial = -sum(y * log(mu) + (1 - y) * log(1 - mu)),
    poisson  = -sum(y * log(pmax(mu, 1e-12)) - mu))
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
cv_pgee_v2 <- function(X, y, id, lambdas, K = 4, ...) {
  lambdas <- sort(lambdas)                              # increasing: larger lambda = sparser
  clusters <- unique(id)
  fold_of_cluster <- sample(rep_len(seq_len(K), length(clusters)))
  fold <- fold_of_cluster[match(id, clusters)]
  fold_error <- matrix(NA, K, length(lambdas))          # fold x lambda, summed loss on held-out data
  for (k in seq_len(K)) {
    train <- fold != k
    for (j in seq_along(lambdas)) {
      fit <- pgee_v2(X[train, , drop = FALSE], y[train], id[train], lambda = lambdas[j], ...)
      mu  <- predict_pgee_v2(fit, X[!train, , drop = FALSE])
      fold_error[k, j] <- neg_loglik(y[!train], mu, fit$family)
    }
  }
  # Paper's criterion: aggregated error (here per observation, which has the same minimizer).
  cv_error <- colSums(fold_error) / length(y)
  j_best <- which.min(cv_error)

  # One-standard-error rule.
  n_heldout <- tabulate(fold, K)                        # observations held out in each fold
  per_obs   <- fold_error / n_heldout                   # fold-level error per observation
  cv_se     <- apply(per_obs, 2, sd) / sqrt(K)
  j_1se     <- max(which(cv_error <= cv_error[j_best] + cv_se[j_best]))

  list(lambdas = lambdas, cv_error = cv_error, cv_se = cv_se,
       lambda_best = lambdas[j_best], lambda_1se = lambdas[j_1se])
}

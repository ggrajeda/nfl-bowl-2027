# Fast SCAD-penalized GEE (Wang, Zhou and Qu 2012) for independence or exchangeable
# working correlation, gaussian (identity) or binomial (logit) outcomes.
#
# The exchangeable inverse is applied in closed form through cluster sums, so one
# iteration costs O(N p^2) regardless of cluster size (the PGEE package builds each
# cluster's m x m matrix). Iteration, as in the paper:
#   beta <- beta + (H + c E)^-1 (S - c E beta),   E = diag(q_lambda(|beta_j|) / (eps + |beta_j|))
# with S, H the GEE score and sensitivity. `pen_scale` sets c: "n" (clusters; the
# paper and the PGEE package) or "N" (observations; puts lambda on the coefficient
# scale when covariates vary within cluster and clusters are large).
scad_deriv <- function(theta, lambda, a = 3.7)
  lambda * (theta <= lambda) + pmax(a * lambda - theta, 0) / (a - 1) * (theta > lambda)

pgee_fast <- function(X, y, id, family = c("gaussian", "binomial"), corstr = c("independence", "exchangeable"),
                      lambda = 0, pen = rep(TRUE, ncol(X)), pen_scale = c("N", "n"), beta0 = NULL,
                      eps = 1e-6, maxiter = 200, tol = 1e-7) {
  force(pen); family <- match.arg(family); corstr <- match.arg(corstr); pen_scale <- match.arg(pen_scale)
  X <- cbind(`(Intercept)` = 1, X); pen <- c(FALSE, pen); p <- ncol(X); N <- nrow(X)
  id <- as.integer(factor(id)); n <- max(id); m <- tabulate(id, n)
  cc <- if (pen_scale == "N") N else n
  # Start from the ordinary GLM fit (as the PGEE package does): zero is an absorbing
  # point of the penalized iteration, so it must not be used as a starting value.
  beta <- if (is.null(beta0)) coef(glm.fit(X, y, family = if (family == "binomial") binomial() else gaussian())) else beta0
  rho <- 0; phi <- 1; conv <- FALSE
  pieces <- function(beta) {
    eta <- drop(X %*% beta)
    if (family == "binomial") { mu <- plogis(eta); a <- sqrt(mu * (1 - mu)) } else { mu <- eta; a <- rep(1, N) }
    r <- (y - mu) / a                                    # Pearson residuals
    if (family == "gaussian") phi <<- sum(r^2) / (N - sum(abs(beta) > 1e-3))
    sr <- drop(rowsum(r, id, reorder = TRUE))
    if (corstr == "exchangeable")
      rho <<- max(min((sum(sr^2) - sum(r^2)) / (phi * sum(m * (m - 1))), 0.95), 0)
    c1 <- 1 / (1 - rho); c2 <- rho / (1 + (m - 1) * rho)
    Xt <- X * a; Sx <- rowsum(Xt, id, reorder = TRUE)
    Si <- c1 * (rowsum(Xt * r, id, reorder = TRUE) - Sx * (c2 * sr)) / phi      # n x p cluster scores
    H <- c1 * (crossprod(Xt) - crossprod(Sx * sqrt(c2))) / phi
    list(S = colSums(Si), H = H, Si = Si)
  }
  for (it in seq_len(maxiter)) {
    g <- pieces(beta)
    E <- ifelse(pen, scad_deriv(abs(beta), lambda) / (eps + abs(beta)), 0)
    step <- solve(g$H + cc * diag(E, p), g$S - cc * E * beta)
    beta <- beta + step
    if (max(abs(step)) < tol) { conv <- TRUE; break }
  }
  g <- pieces(beta); E <- ifelse(pen, scad_deriv(abs(beta), lambda) / (eps + abs(beta)), 0)
  Binv <- solve(g$H + cc * diag(E, p)); V <- Binv %*% crossprod(g$Si) %*% Binv
  names(beta) <- colnames(X)
  list(beta = beta, se = setNames(sqrt(diag(V)), colnames(X)), rho = rho, phi = phi, iter = it, converged = conv,
       selected = setNames(abs(beta) > 1e-3, colnames(X)), lambda = lambda)
}

predict_pgee <- function(fit, X, family) {
  eta <- drop(cbind(1, X) %*% fit$beta); if (family == "binomial") plogis(eta) else eta
}

# Player-grouped K-fold CV over a lambda grid (each fit started from the fold's unpenalized GEE).
# Loss: mean squared error (gaussian) or mean binomial deviance (binomial) on held-out clusters.
cv_pgee <- function(X, y, id, lambdas, K = 5, ...) {
  a <- list(...); family <- if (is.null(a$family)) "gaussian" else a$family
  ids <- unique(id); fold <- sample(rep_len(seq_len(K), length(ids)))[match(id, ids)]
  loss <- matrix(NA, K, length(lambdas))
  for (k in seq_len(K)) {
    tr <- fold != k; b <- pgee_fast(X[tr, , drop = FALSE], y[tr], id[tr], lambda = 0, ...)$beta   # unpenalized GEE start
    for (j in seq_along(lambdas)) {
      f <- pgee_fast(X[tr, , drop = FALSE], y[tr], id[tr], lambda = lambdas[j], beta0 = b, ...)
      mu <- predict_pgee(f, X[!tr, , drop = FALSE], family); yy <- y[!tr]
      loss[k, j] <- if (family == "binomial") -2 * mean(yy * log(mu) + (1 - yy) * log(1 - mu)) else mean((yy - mu)^2)
    }
  }
  cvm <- colMeans(loss); cvse <- apply(loss, 2, sd) / sqrt(K); jmin <- which.min(cvm)
  j1se <- max(which(cvm <= cvm[jmin] + cvse[jmin]))
  list(lambdas = lambdas, cvm = cvm, cvse = cvse, lambda_min = lambdas[jmin], lambda_1se = lambdas[j1se])
}

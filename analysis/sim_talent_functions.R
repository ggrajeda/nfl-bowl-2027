# sim_talent_functions.R: settings and functions for the latent-talent simulation
# (informative cluster size), built on the pass-rusher data of set 1 ("DL pressure").
#
# Idea: every player has a latent talent t_i. Talent (a) raises his pressure rate,
# (b) changes how strongly some covariates matter, and (c) earns him more snaps.
# Because talented players contribute more plays, an ordinary (play-weighted) GEE/PGEE
# describes talented players; a cluster-weighted one (weights 1/m_i) describes the
# average player. The question is how this affects estimates and variable selection.
#
# Design, for one data set:
#   1. n = 76 players (the number in set 1). Talent t_i ~ N(0, 1).
#   2. Cluster size. u_i = Phi(t_i); q_i ~ Beta(kappa u_i, kappa (1 - u_i)), which has mean u_i;
#      m_i = the q_i-th quantile of the 76 real cluster sizes (50 to 1240 plays). Larger kappa
#      ties m_i more tightly to talent. Control scenario: q_i ~ Uniform(0, 1), unrelated to talent.
#   3. Covariates. Each simulated player gets a real "donor" player from set 1 (at random) and
#      m_i of the donor's plays, drawn with replacement. This keeps the real covariates, their
#      correlations, and the player-level variables (edge, weight, ...) constant within a player.
#   4. Outcome (pressure, 0/1):
#        logit P(y_ij = 1 | t_i) = beta_0 + x_ij' beta + sigma t_i + t_i * x_ij' gamma
#      beta: edge, get_off, down3, score_diff matter for every player. gamma lets talent
#      change two slopes: get_off (matters more for talented players) and f_shotgun
#      (helps talented players, hurts below-average ones). f_shotgun's small main effect
#      (-0.08) is chosen so that, averaged over players, its effect is about zero: it is a
#      noise variable for the average player but a real one in a play-weighted analysis.
#
# Used by analysis/sim_talent_task.R (one task on the cluster) and analysis/sim_talent_collect.R.
# Needs output/playlevel_sets.rds (built by analysis/explore_playlevel.R).
source("analysis/pgee_v2.R")

# --- Settings ------------------------------------------------------------------------------
SET1  <- readRDS("output/playlevel_sets.rds")[[1]]           # "DL pressure ~ kinematics + situation"
COVS  <- c(SET1$unpen, SET1$pen)                              # edge (unpenalized) + 41 candidates
X_REAL <- as.matrix(SET1$d[, COVS])                           # real covariates, standardized
ROWS_BY_PLAYER <- split(seq_len(nrow(X_REAL)), SET1$d$id)     # each real player's plays
SIZES <- as.numeric(lengths(ROWS_BY_PLAYER))                  # empirical cluster sizes
N_PLAYERS <- length(SIZES)                                    # 76

SCENARIOS <- data.frame(name  = c("non-informative", "kappa = 2", "kappa = 10", "kappa = 50"),
                        kappa = c(NA, 2, 10, 50))
REPS <- 100                                                   # replications per scenario

BETA0 <- qlogis(0.10)                                         # about 10% pressure rate
BETA  <- setNames(rep(0, length(COVS)), COVS)
BETA[c("edge", "get_off", "down3", "score_diff", "f_shotgun")] <- c(0.3, -0.4, 0.3, 0.2, -0.08)
SIGMA <- 0.5                                                  # talent shifts the log-odds
GAMMA <- c(get_off = -0.2, f_shotgun = 0.4)                   # talent changes these slopes
ACTIVE <- c("get_off", "down3", "score_diff")                 # penalized covariates that matter for the average player
TALENT_ONLY <- "f_shotgun"                                    # matters only through talent

ITERATIONS <- 100     # the paper uses 30; with clusters of up to 1240 plays, 30 do not always converge
N_LAMBDA   <- 8       # lambda grid per method: lambda_max * exp(seq(0, log(0.02), length.out = 8))
K_FOLDS    <- 4

# --- Data generation -----------------------------------------------------------------------
draw_players <- function(kappa, n = N_PLAYERS) {
  t <- rnorm(n)
  q <- if (is.na(kappa)) runif(n) else rbeta(n, kappa * pnorm(t), kappa * (1 - pnorm(t)))
  m <- as.numeric(quantile(SIZES, q, type = 1))               # type 1: an actually observed size
  donor <- sample.int(N_PLAYERS, n, replace = TRUE)
  list(t = t, m = m, donor = donor)
}

# Covariate rows for players with sizes m and the given donors.
draw_rows <- function(m, donor) {
  unlist(lapply(seq_along(m), function(i) {
    r <- ROWS_BY_PLAYER[[donor[i]]]
    r[sample.int(length(r), m[i], replace = TRUE)]
  }))
}

# Linear predictor given covariates X and each row's talent t.
linear_predictor <- function(X, t) {
  drop(BETA0 + X %*% BETA + SIGMA * t + t * (X[, names(GAMMA)] %*% GAMMA))
}

generate_talent_data <- function(kappa) {
  pl <- draw_players(kappa)
  X  <- X_REAL[draw_rows(pl$m, pl$donor), , drop = FALSE]
  id <- rep(seq_along(pl$m), pl$m)
  y  <- rbinom(length(id), 1, plogis(linear_predictor(X, pl$t[id])))
  list(X = X, y = y, id = id, t = pl$t, m = pl$m)
}

# --- True values (computed numerically) -----------------------------------------------------
# With a logistic model and talent integrated out, the population-averaged coefficients are
# not beta; we compute them from a very large sample. Two targets:
#   player-average: every player counts equally (what cluster-weighted GEE estimates);
#   play-average:   every play counts equally, so players count in proportion to m_i
#                   (what ordinary independence GEE estimates under this scenario).
# The response is replaced by its probability given talent (less Monte Carlo noise).
true_values <- function(kappa, n_big = 20000, plays_each = 40) {
  pl <- draw_players(kappa, n_big)
  X  <- X_REAL[draw_rows(rep(plays_each, n_big), pl$donor), , drop = FALSE]
  id <- rep(seq_len(n_big), each = plays_each)
  p  <- plogis(linear_predictor(X, pl$t[id]))
  fit <- function(w) suppressWarnings(glm.fit(cbind("(Intercept)" = 1, X), p, weights = w,
                                              family = binomial()))$coefficients
  rbind(player_average = fit(rep(1, length(p))), play_average = fit(pl$m[id]))
}

# --- Fitting --------------------------------------------------------------------------------
# Data-driven lambda grid (as glmnet does): lambda_max is the smallest lambda at which every
# penalized coefficient is zero, |S_j| / n at the fit with only the unpenalized terms.
lambda_grid <- function(X, y, id, weights) {
  w <- weights * length(y) / sum(weights)
  X0 <- cbind(1, X[, SET1$unpen, drop = FALSE])
  mu <- suppressWarnings(glm.fit(X0, y, weights = w, family = binomial()))$fitted.values
  lambda_max <- max(abs(crossprod(X[, SET1$pen], w * (y - mu)))) / length(unique(id))
  lambda_max * exp(seq(0, log(0.02), length.out = N_LAMBDA))
}

METHODS <- list(
  independence     = list(corstr = "independence", weighted = FALSE),
  exchangeable     = list(corstr = "exchangeable", weighted = FALSE),
  cluster_weighted = list(corstr = "independence", weighted = TRUE))

# One data set: GEE (lambda = 0) and PGEE (CV minimum and 1-SE) with each method.
one_talent_replication <- function(kappa) {
  dat <- generate_talent_data(kappa)
  out <- list(m = dat$m, t = dat$t, cor_talent_size = cor(dat$t, dat$m, method = "spearman"),
              estimates = list(), se = list(), selected = list(), lambda = list(), converged = list())
  for (meth in names(METHODS)) {
    cfg <- METHODS[[meth]]
    w <- if (cfg$weighted) 1 / dat$m[dat$id] else rep(1, length(dat$y))
    fit_at <- function(lambda) pgee_v2(dat$X, dat$y, dat$id, "binomial", cfg$corstr, lambda,
                                       unpenalized = SET1$unpen, weights = w, iterations = ITERATIONS)
    gee <- fit_at(0)
    lambdas <- lambda_grid(dat$X, dat$y, dat$id, w)
    cv <- cv_pgee_v2(dat$X, dat$y, dat$id, lambdas, K = K_FOLDS, weights = w, family = "binomial",
                     corstr = cfg$corstr, unpenalized = SET1$unpen, iterations = ITERATIONS)
    fits <- list(gee = gee, pgee_min = fit_at(cv$lambda_best), pgee_1se = fit_at(cv$lambda_1se))
    for (f in names(fits)) {
      key <- paste(meth, f, sep = ".")
      out$estimates[[key]] <- fits[[f]]$coefficients
      out$se[[key]]        <- fits[[f]]$se
      out$selected[[key]]  <- fits[[f]]$selected
      out$converged[[key]] <- fits[[f]]$converged
      out$lambda[[key]]    <- fits[[f]]$lambda
    }
  }
  out
}

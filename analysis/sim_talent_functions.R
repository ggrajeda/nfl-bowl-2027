# sim_talent_functions.R: settings and functions for the latent-talent simulation
# (informative cluster size), shaped like the receiver-separation data (set 3).
#
# Idea: every player has a latent talent t_i. Talent (a) raises his outcome, (b) changes how
# strongly some covariates matter, and (c) earns him more plays. Because talented players
# contribute more plays, an ordinary (play-weighted) GEE/PGEE describes talented players; a
# cluster-weighted one (weights 1/m_i) describes the average player.
#
# Design, for one data set:
#   1. n = 85 players (as in the receiver data). Talent t_i ~ N(0, 1).
#   2. Cluster size. u_i = Phi(t_i), the talent percentile; q_i ~ Beta(kappa u_i, kappa (1 - u_i)),
#      which has mean u_i; m_i = the q_i-th quantile of the 85 real receiver cluster sizes
#      (50 to 1287 plays). Larger kappa ties m_i more tightly to talent.
#      Control scenario: q_i ~ Uniform(0, 1), unrelated to talent.
#   3. Covariates: p = 51 (as in the receiver data), a new draw on every play,
#      x_ij ~ N(0, Sigma) with Sigma_jk = 0.5^|j - k|.
#   4. Outcome (continuous, like separation):
#        Y_ij = x_ij' beta + SIGMA_T * t_i + t_i * x_ij' gamma + eps_ij,   eps_ij ~ N(0, 1)
#      beta: x1, x2, x3 matter for every player. gamma: talent strengthens x1, and x4
#      matters only through talent (helps talented players, hurts weak ones).
#
# True values are exact. Talent has mean 0 over players, so the player-average coefficients
# are beta. Over plays, talent has mean T_PLAY = E(m t) / E(m) > 0 (better players play more),
# so the play-average coefficients are beta + gamma * T_PLAY (intercept SIGMA_T * T_PLAY).
# The player-average is the target; ordinary independence GEE estimates the play-average.
#
# Used by analysis/sim_talent_task.R (one task on the cluster) and analysis/sim_talent_collect.R.
# Needs output/playlevel_sets.rds (built by analysis/explore_playlevel.R), for the cluster sizes.
source("analysis/pgee_v2.R")

# --- Settings ------------------------------------------------------------------------------
SET3  <- readRDS("output/playlevel_sets.rds")[[3]]           # "WR separation ~ route + kinematics"
SIZES <- as.numeric(table(SET3$d$id))                         # empirical cluster sizes
N_PLAYERS <- length(SIZES)                                    # 85
rm(SET3)

SCENARIOS <- data.frame(name  = c("non-informative", "kappa = 2", "kappa = 10", "kappa = 50"),
                        kappa = c(NA, 2, 10, 50))
REPS <- 100                                                   # replications per scenario

P     <- 51
COVS  <- paste0("x", seq_len(P))
SIGMA_X <- 0.5^abs(outer(seq_len(P), seq_len(P), "-"))      # AR(1) correlation 0.5
BETA  <- setNames(rep(0, P), COVS)
BETA[c("x1", "x2", "x3")] <- c(0.4, 0.3, 0.2)
GAMMA <- c(x1 = 0.2, x4 = 0.3)                                # talent changes these slopes
SIGMA_T <- 0.5                                                # talent shifts the outcome
ACTIVE      <- c("x1", "x2", "x3")                            # matter for the average player
TALENT_ONLY <- "x4"                                           # matters only through talent
TRACKED     <- c("x1", "x4")                                  # summarized in detail

ITERATIONS <- 100     # the paper uses 30; with clusters of up to 1287 plays, 30 do not always converge
N_LAMBDA   <- 8       # lambda grid per method: lambda_max * exp(seq(0, log(0.02), length.out = 8))
K_FOLDS    <- 4

# --- Data generation -----------------------------------------------------------------------
draw_players <- function(kappa, n = N_PLAYERS) {
  t <- rnorm(n)
  q <- if (is.na(kappa)) runif(n) else rbeta(n, kappa * pnorm(t), kappa * (1 - pnorm(t)))
  m <- as.numeric(quantile(SIZES, q, type = 1))               # type 1: an actually observed size
  list(t = t, m = m)
}

generate_talent_data <- function(kappa) {
  pl <- draw_players(kappa)
  id <- rep(seq_along(pl$m), pl$m)
  N  <- length(id)
  X  <- matrix(rnorm(N * P), N, P) %*% chol(SIGMA_X)
  colnames(X) <- COVS
  t  <- pl$t[id]                                              # each play's player talent
  y  <- drop(X %*% BETA + SIGMA_T * t + t * (X[, names(GAMMA)] %*% GAMMA) + rnorm(N))
  list(X = X, y = y, id = id, t = pl$t, m = pl$m)
}

# --- True values (exact, up to T_PLAY) ------------------------------------------------------
# T_PLAY = E(m t) / E(m), the average talent per play; computed from a million simulated players.
true_values <- function(kappa) {
  pl <- draw_players(kappa, 1e6)
  t_play <- sum(pl$m * pl$t) / sum(pl$m)
  player <- c("(Intercept)" = 0, BETA)
  play   <- player
  play["(Intercept)"] <- SIGMA_T * t_play
  play[names(GAMMA)]  <- play[names(GAMMA)] + GAMMA * t_play
  rbind(player_average = player, play_average = play)
}

# --- Fitting --------------------------------------------------------------------------------
# Data-driven lambda grid (as glmnet does): lambda_max is the smallest lambda at which every
# penalized coefficient is zero, |S_j| / n at the intercept-only fit.
lambda_grid <- function(X, y, id, weights) {
  w  <- weights * length(y) / sum(weights)
  mu <- sum(w * y) / sum(w)
  lambda_max <- max(abs(crossprod(X, w * (y - mu)))) / length(unique(id))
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
              estimates = list(), se = list(), selected = list(), lambda = list(), converged = list(),
              tau = list())
  for (meth in names(METHODS)) {
    cfg <- METHODS[[meth]]
    w <- if (cfg$weighted) 1 / dat$m[dat$id] else rep(1, length(dat$y))
    fit_at <- function(lambda) pgee_v2(dat$X, dat$y, dat$id, "gaussian", cfg$corstr, lambda,
                                       weights = w, iterations = ITERATIONS)
    gee <- fit_at(0)
    lambdas <- lambda_grid(dat$X, dat$y, dat$id, w)
    cv <- cv_pgee_v2(dat$X, dat$y, dat$id, lambdas, K = K_FOLDS, weights = w, family = "gaussian",
                     corstr = cfg$corstr, iterations = ITERATIONS)
    fits <- list(gee = gee, pgee_min = fit_at(cv$lambda_best), pgee_1se = fit_at(cv$lambda_1se))
    for (f in names(fits)) {
      key <- paste(meth, f, sep = ".")
      out$estimates[[key]] <- fits[[f]]$coefficients
      out$se[[key]]        <- fits[[f]]$se
      out$selected[[key]]  <- fits[[f]]$selected
      out$converged[[key]] <- fits[[f]]$converged
      out$lambda[[key]]    <- fits[[f]]$lambda
      out$tau[[key]]       <- fits[[f]]$tau
    }
  }
  out
}

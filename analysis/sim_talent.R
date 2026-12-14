# sim_talent.R: the latent-talent simulation (informative cluster size), shaped like the
# receiver data.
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
# Run from the repository root:
#   Rscript analysis/sim_talent.R <task>    one replication (task 1-400 = 4 scenarios x 100);
#                                           on the cluster: sbatch slurm/sim_talent.sbatch
#   Rscript analysis/sim_talent.R collect   summarize into output/sim_talent_summary.csv
# Needs output/analysis_sets.rds (from data.R), for the real receiver cluster sizes.
source("analysis/functions.R")

# --- Settings ------------------------------------------------------------------------------
SIZES <- as.numeric(table(readRDS("output/analysis_sets.rds")$receivers$d$id))   # real cluster sizes
N_PLAYERS <- length(SIZES)                                    # 85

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
# Lambda grid: lambda_grid() in functions.R, N_LAMBDA values from lambda_max down to 0.02 * lambda_max.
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
    lambdas <- lambda_grid(dat$X, dat$y, dat$id, N_LAMBDA, 0.02, w)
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

# --- Run: one task, or collect ---------------------------------------------------------------
if (sys.nframe() == 0L) {
  arg <- commandArgs(trailingOnly = TRUE)[1]
  if (identical(arg, "collect")) {
    # --- Read the task files; report missing tasks -----------------------------------------------
    n_tasks <- nrow(SCENARIOS) * REPS
    files   <- sprintf("output/sim_talent/task_%03d.rds", seq_len(n_tasks))
    missing <- which(!file.exists(files))
    if (length(missing) > 0) {
      runs <- split(missing, cumsum(c(1, diff(missing) != 1)))
      spec <- paste(sapply(runs, function(r) if (length(r) == 1) r else paste0(r[1], "-", r[length(r)])), collapse = ",")
      cat(length(missing), "tasks missing. Rerun them with:\n  sbatch --array=", spec, " slurm/sim_talent.sbatch\n\n", sep = "")
    }
    results <- lapply(files[file.exists(files)], readRDS)
    if (length(results) == 0) stop("no task files found in output/sim_talent/")

    # --- True values (see the top of this file) ------------------------------------------
    set.seed(1)
    truth <- lapply(SCENARIOS$kappa, true_values)
    names(truth) <- SCENARIOS$name
    truth_table <- do.call(rbind, lapply(names(truth), function(s)
      data.frame(scenario = s, target = rownames(truth[[s]]), truth[[s]], check.names = FALSE)))
    write.csv(truth_table, "output/sim_talent_truth.csv", row.names = FALSE)

    # --- Summaries --------------------------------------------------------------------------------
    # For each scenario and method (independence / exchangeable / cluster_weighted, each as GEE,
    # PGEE at the CV minimum and PGEE at the 1-SE lambda):
    #   x1_*, x4_*: mean estimate, bias against the player-average truth, SD across
    #     replications, coverage of the 95% interval (GEE only; PGEE intervals for dropped
    #     coefficients do not exist), and how often the covariate is selected.
    #     x1 matters for everyone and more for talented players; x4 matters only through talent.
    #   TP: average number of the 3 ACTIVE covariates selected.
    #   FP: average number of the other penalized covariates selected (TALENT_ONLY excluded).
    #   converged: share of fits that converged.
    summarize <- function(res, scen) {
      tv  <- truth[[scen]]["player_average", ]
      pen <- COVS
      noise <- setdiff(pen, c(ACTIVE, TALENT_ONLY))
      keys <- names(res[[1]]$estimates)
      do.call(rbind, lapply(keys, function(k) {
        est <- sapply(res, function(r) r$estimates[[k]])
        se  <- sapply(res, function(r) r$se[[k]])
        sel <- sapply(res, function(r) r$selected[[k]])
        row <- data.frame(scenario = scen, method = sub("\\..*", "", k), fit = sub(".*\\.", "", k),
                          reps = length(res),
                          cor_talent_size = mean(sapply(res, `[[`, "cor_talent_size")))
        for (v in TRACKED) {
          row[[paste0(v, "_mean")]]  <- mean(est[v, ])
          row[[paste0(v, "_bias")]]  <- mean(est[v, ]) - tv[v]
          row[[paste0(v, "_sd")]]    <- sd(est[v, ])
          row[[paste0(v, "_cover")]] <- if (grepl("^gee", sub(".*\\.", "", k)))
            mean(abs(est[v, ] - tv[v]) <= 1.96 * se[v, ], na.rm = TRUE) else NA
          row[[paste0(v, "_selected")]] <- mean(sel[v, ])
        }
        row$TP <- mean(colSums(sel[ACTIVE, , drop = FALSE]))
        row$FP <- mean(colSums(sel[noise, , drop = FALSE]))
        row$converged <- mean(sapply(res, function(r) r$converged[[k]]))
        row
      }))
    }

    by_scenario <- split(results, sapply(results, `[[`, "scenario"))
    summary_table <- do.call(rbind, lapply(SCENARIOS$name[SCENARIOS$name %in% names(by_scenario)],
                                           function(s) summarize(by_scenario[[s]], s)))
    rownames(summary_table) <- NULL
    write.csv(summary_table, "output/sim_talent_summary.csv", row.names = FALSE)

    cat("True values (player-average = target of cluster-weighted GEE; play-average = target of\n",
        "ordinary independence GEE):\n", sep = "")
    print(truth_table[, c("scenario", "target", "(Intercept)", union(TRACKED, ACTIVE))], digits = 3)
    cat("\nSummary (bias against the player-average truth):\n")
    print(summary_table, digits = 3)
    cat("\nWrote output/sim_talent_summary.csv and output/sim_talent_truth.csv\n")
  } else {
    task <- as.integer(arg)
    if (is.na(task) || task < 1 || task > nrow(SCENARIOS) * REPS)
      stop("task must be between 1 and ", nrow(SCENARIOS) * REPS)
    scenario <- (task - 1) %/% REPS + 1
    rep      <- (task - 1) %% REPS + 1

    set.seed(2027 * 1000 + task)                 # a different, reproducible seed for every task
    start  <- Sys.time()
    result <- one_talent_replication(SCENARIOS$kappa[scenario])
    result$scenario <- SCENARIOS$name[scenario]; result$rep <- rep; result$task <- task

    dir.create("output/sim_talent", recursive = TRUE, showWarnings = FALSE)
    saveRDS(result, sprintf("output/sim_talent/task_%03d.rds", task))
    cat(sprintf("task %d: %s, replication %d done in %.1f minutes\n",
                task, SCENARIOS$name[scenario], rep, as.numeric(Sys.time() - start, units = "mins")))
  }
}

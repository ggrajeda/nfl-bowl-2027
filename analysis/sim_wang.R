# sim_wang.R: reproduces Wang, Zhou and Qu (2012), Example 1 (Section 5, Tables 1 and 2).
#
# Run from the repository root:
#   Rscript analysis/sim_wang.R <task>    one replication (task 1-200: rho = 0.5 for 1-100, 0.8 for 101-200);
#                                         on the cluster: sbatch slurm/sim_wang.sbatch
#   Rscript analysis/sim_wang.R collect   combine the tasks into the paper's Tables 1 and 2
# Sourcing this file (e.g. from view_data.qmd) only defines the settings and functions.
source("analysis/functions.R")

RHOS    <- c(0.5, 0.8)                                       # true within-cluster correlation
REPS    <- 100                                               # replications per rho (paper: 100)
CORSTRS <- c("independence", "exchangeable", "ar1")          # working correlations compared
LAMBDAS <- exp(seq(log(0.05), log(1.5), length.out = 8))     # CV grid (not reported in the paper)

n <- 200; m <- 4; p <- 200
beta_true <- c(2, 3, 1.5, 2, rep(0, p - 4))
active    <- which(beta_true != 0)

# One simulated data set from the paper's Example 1.
generate_example1 <- function(rho) {
  N  <- n * m
  id <- rep(1:n, each = m)
  Sigma <- 0.5^abs(outer(1:(p - 1), 1:(p - 1), "-"))                       # AR(1), correlation 0.5
  X <- cbind(rbinom(N, 1, 0.5),                                             # x_1 ~ Bernoulli(0.5)
             matrix(rnorm(N * (p - 1)), N) %*% chol(Sigma))                 # x_2..x_200 ~ N(0, Sigma)
  colnames(X) <- paste0("x", 1:p)
  # exchangeable errors with variance 1: shared part sqrt(rho) per cluster + own part sqrt(1 - rho)
  errors <- sqrt(rho) * rnorm(n)[id] + sqrt(1 - rho) * rnorm(N)
  list(X = X, y = drop(X %*% beta_true) + errors, id = id)
}

# The paper's model-selection summaries for one estimate b:
# U = misses at least one true covariate; O = keeps all true covariates plus at least one extra;
# EXACT = keeps exactly the true covariates; TP / FP = number of true / false covariates kept.
selection_summary <- function(b) {
  kept <- b != 0
  tp <- sum(kept[active]); fp <- sum(kept[-active])
  c(MSE = sum((b - beta_true)^2),
    U = tp < length(active), O = tp == length(active) && fp > 0,
    EXACT = tp == length(active) && fp == 0, TP = tp, FP = fp)
}

# Everything the paper computes on one data set.
one_replication <- function(rho) {
  d <- generate_example1(rho)
  table1 <- list(); table2 <- list()
  for (cs in CORSTRS) {
    # Unpenalized GEE (lambda = 0) on all 200 covariates
    gee <- pgee_v2(d$X, d$y, d$id, corstr = cs, lambda = 0, intercept = FALSE)
    table1[[paste("GEE", cs)]] <- selection_summary(gee$coefficients)

    # Oracle GEE: only the four true covariates
    oracle <- pgee_v2(d$X[, active], d$y, d$id, corstr = cs, lambda = 0, intercept = FALSE)
    b <- rep(0, p); b[active] <- oracle$coefficients
    table1[[paste("Oracle", cs)]] <- c(MSE = sum((b - beta_true)^2), U = NA, O = NA, EXACT = NA, TP = NA, FP = NA)

    # PGEE with lambda chosen by 4-fold CV (paper: minimum CV error)
    cv   <- cv_pgee_v2(d$X, d$y, d$id, lambdas = LAMBDAS, K = 4, corstr = cs, intercept = FALSE)
    pgee <- pgee_v2(d$X, d$y, d$id, corstr = cs, lambda = cv$lambda_best, intercept = FALSE)
    table1[[paste("PGEE", cs)]] <- selection_summary(pgee$coefficients)
    table2[[cs]] <- data.frame(corstr = cs, coef = paste0("beta", active), truth = beta_true[active],
                               estimate = pgee$coefficients[active], se = pgee$se[active],
                               lambda = cv$lambda_best)
  }
  list(table1 = do.call(rbind, table1), table2 = do.call(rbind, table2))
}

# Paper's Table 1: average over replications. `reps` is a list of one_replication() results.
make_table1 <- function(reps) {
  stacked <- simplify2array(lapply(reps, function(r) r$table1))          # method x measure x replication
  round(apply(stacked, c(1, 2), mean), 3)
}

# Paper's Table 2 (PGEE): |bias|, SD1 = mean sandwich SE, SD2 = SD of estimates, CP = 95% coverage (%).
make_table2 <- function(reps) {
  est <- do.call(rbind, lapply(reps, function(r) r$table2))
  groups <- split(est, list(est$corstr, est$coef))
  tab <- do.call(rbind, lapply(groups, function(g) data.frame(
    corstr = g$corstr[1], coef = g$coef[1],
    Bias = abs(mean(g$estimate - g$truth)),
    SD1  = mean(g$se, na.rm = TRUE),
    SD2  = sd(g$estimate),
    CP   = 100 * mean(abs(g$estimate - g$truth) <= 1.96 * g$se, na.rm = TRUE))))
  tab <- tab[order(tab$corstr, tab$coef), ]
  rownames(tab) <- NULL
  tab
}

# --- Run: one task, or collect ---------------------------------------------------------------
if (sys.nframe() == 0L) {
  arg <- commandArgs(trailingOnly = TRUE)[1]
  if (identical(arg, "collect")) {
    files <- list.files("output/sim_wang", pattern = "^task_\\d+\\.rds$", full.names = TRUE)
    if (length(files) == 0) stop("no finished tasks in output/sim_wang/")
    results <- lapply(files, readRDS)

    done    <- sapply(results, `[[`, "task")
    missing <- setdiff(seq_len(length(RHOS) * REPS), done)
    cat(length(done), "of", length(RHOS) * REPS, "tasks finished\n")
    # Write the missing tasks as ranges (e.g. "2-100,102-200"), the format sbatch --array accepts.
    as_ranges <- function(x) {
      runs <- split(x, cumsum(c(1, diff(x) != 1)))
      paste(sapply(runs, function(r) if (length(r) == 1) r else paste0(r[1], "-", r[length(r)])), collapse = ",")
    }
    if (length(missing)) cat("Missing tasks; resubmit with: sbatch --array=", as_ranges(missing), " slurm/sim_wang.sbatch\n", sep = "")

    table1_all <- list(); table2_all <- list()
    for (rho in RHOS) {
      reps <- results[sapply(results, `[[`, "rho") == rho]
      if (length(reps) == 0) next
      t1 <- make_table1(reps); t2 <- make_table2(reps)
      cat(sprintf("\n===== rho = %.1f (%d replications) =====\n", rho, length(reps)))
      cat("\nTable 1: MSE, under (U) / over (O) / exact selection, true and false positives\n")
      print(t1)
      cat("\nTable 2 (PGEE): |bias|, sandwich SD (SD1), empirical SD (SD2), 95% coverage (CP, %)\n")
      print(t2, digits = 3)
      table1_all[[length(table1_all) + 1]] <- data.frame(rho = rho, method = rownames(t1), t1, row.names = NULL)
      table2_all[[length(table2_all) + 1]] <- data.frame(rho = rho, t2)
    }
    write.csv(do.call(rbind, table1_all), "output/sim_wang_table1.csv", row.names = FALSE)
    write.csv(do.call(rbind, table2_all), "output/sim_wang_table2.csv", row.names = FALSE)
    cat("\nWrote output/sim_wang_table1.csv and output/sim_wang_table2.csv\n")
  } else {
    task <- as.integer(arg)
    if (is.na(task) || task < 1 || task > length(RHOS) * REPS) stop("task must be between 1 and ", length(RHOS) * REPS)
    rho <- RHOS[(task - 1) %/% REPS + 1]
    rep <- (task - 1) %% REPS + 1

    set.seed(2012 * 1000 + task)                 # a different, reproducible seed for every task
    start  <- Sys.time()
    result <- one_replication(rho)
    result$rho <- rho; result$rep <- rep; result$task <- task

    dir.create("output/sim_wang", recursive = TRUE, showWarnings = FALSE)
    saveRDS(result, sprintf("output/sim_wang/task_%03d.rds", task))
    cat(sprintf("task %d: rho = %.1f, replication %d done in %.1f minutes\n",
                task, rho, rep, as.numeric(Sys.time() - start, units = "mins")))
  }
}

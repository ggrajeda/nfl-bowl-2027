# Simulation: PGEE variable selection with few, large, unequal clusters, with and without
# informative cluster size (ICS). Mirrors the NFL design: ~50-100 players, ~20-600 plays each,
# player-level covariates (like Combine measures) plus play-level covariates (like down, coverage).
#
# Model, player i = 1..n, play j = 1..m_i:
#   Y_ij = Z_i' gamma + W_ij' beta + W_ij,3 * u_i + b_i + e_ij
#   Z_i  ~ N(0, AR1(0.5)), pZ = 10, gamma = (0.5, 0.15, 0, ..., 0)     player-level
#   W_ij ~ N(0, AR1(0.5)), pW = 10, beta  = (0.5, 0.15, 0, ..., 0)     play-level
#   b_i ~ N(0, sb^2) with sb^2 = rho / (1 - rho), e_ij ~ N(0, 1)       within-player correlation ~ rho
#   u_i ~ N(0, tau^2): player-specific slope on W3 (zero for the average player)
#   log m_i = log(100) + 0.8 * (r * driver_i + sqrt(1 - r^2) * noise), r = 0.8, clipped to [20, 600]
#
# Scenarios (what drives cluster size):
#   A  nothing (driver independent)                  non-informative
#   B  ability b_i (better players play more)        informative, but only shifts the intercept
#   C  slope u_i (players helped more by W3 play more) informative and changes the W3 target
# Targets: the player-level truth is (gamma, beta) in every scenario. The play-level truth (what
# independence GEE estimates) is the same except W3, whose coefficient is E[m u] / E[m] (> 0 in C).
# Cluster-weighted GEE (weights 1/m_i) targets the player-level truth.
#
# Methods: GEE (|z| > 1.96) and PGEE (SCAD, player-grouped 5-fold CV, lambda_min and lambda_1se),
# each with independence, exchangeable, and cluster-weighted independence; LASSO (glmnet) if installed.
#
# Usage: Rscript analysis/sim_ics.R [reps = 100] [cores = all but one]
# Writes output/sim_ics_raw.rds (one row per rep x method x term) and output/sim_ics_summary.csv.

source("analysis/pgee_fast.R")
suppressMessages(library(parallel))
args <- commandArgs(TRUE)
R <- if (length(args) >= 1) as.integer(args[1]) else 100
cores <- if (length(args) >= 2) as.integer(args[2]) else max(1, detectCores() - 1)
has_glmnet <- requireNamespace("glmnet", quietly = TRUE)
if (!has_glmnet) message("glmnet not installed: skipping LASSO (install.packages(\"glmnet\") to include it)")

# --- Design ------------------------------------------------------------------------------------
pZ <- 10; pW <- 10; het <- 3; tau <- 0.3
gamma <- c(0.5, 0.15, rep(0, pZ - 2)); beta <- c(0.5, 0.15, rep(0, pW - 2))
terms <- c(paste0("Z", 1:pZ), paste0("W", 1:pW))
truth_player <- setNames(c(gamma, beta), terms)
r_inf <- 0.8; med_m <- 100; sd_logm <- 0.8; m_lo <- 20; m_hi <- 600
lambdas <- exp(seq(log(0.003), log(0.3), length.out = 12))
settings <- expand.grid(scen = c("A", "B", "C"), n = c(50, 100), rho = c(0.05, 0.2), stringsAsFactors = FALSE)

ar1 <- function(p, r = 0.5) r^abs(outer(1:p, 1:p, "-"))
rmvn <- function(k, S) matrix(rnorm(k * ncol(S)), k) %*% chol(S)
draw_m <- function(driver) {
  z <- r_inf * driver + sqrt(1 - r_inf^2) * rnorm(length(driver))
  pmin(pmax(round(med_m * exp(sd_logm * z)), m_lo), m_hi)
}

# Play-level truth for W3: E[m u] / E[m], by Monte Carlo (handles rounding and clipping).
truth_play_W3 <- function(scen, B = 2e6) {
  if (scen != "C") return(0)
  set.seed(1); u <- rnorm(B, 0, tau); m <- draw_m(u / tau); sum(m * u) / sum(m)
}
het_play <- sapply(c(A = "A", B = "B", C = "C"), truth_play_W3)

gen_data <- function(scen, n, rho) {
  sb <- sqrt(rho / (1 - rho)); b <- rnorm(n, 0, sb); u <- rnorm(n, 0, tau)
  driver <- switch(scen, A = rnorm(n), B = b / sb, C = u / tau)
  m <- draw_m(driver); id <- rep(seq_len(n), m); N <- sum(m)
  Z <- rmvn(n, ar1(pZ)); W <- rmvn(N, ar1(pW))
  X <- cbind(Z[id, ], W); colnames(X) <- terms
  y <- drop(X %*% truth_player) + W[, het] * u[id] + b[id] + rnorm(N)
  list(X = X, y = y, id = id, m = m)
}

# --- Methods -------------------------------------------------------------------------------------
variants <- list(ind = list(corstr = "independence", cw = "none"),
                 exch = list(corstr = "exchangeable", cw = "none"),
                 cw = list(corstr = "independence", cw = "inv_size"))

fit_all <- function(d) {
  out <- list()
  add <- function(method, est, sel) out[[method]] <<- data.frame(method = method, term = terms, est = unname(est), sel = unname(sel))
  for (v in names(variants)) {
    a <- variants[[v]]
    g <- pgee_fast(d$X, d$y, d$id, corstr = a$corstr, cw = a$cw, lambda = 0, tol = 1e-6)
    add(paste0("GEE-", v), g$beta[terms], abs(g$beta / g$se)[terms] > 1.96)
    cv <- cv_pgee(d$X, d$y, d$id, lambdas, K = 5, corstr = a$corstr, cw = a$cw, tol = 1e-4, maxiter = 300)
    for (s in c("min", "1se")) {
      f <- pgee_fast(d$X, d$y, d$id, corstr = a$corstr, cw = a$cw, lambda = cv[[paste0("lambda_", s)]],
                     beta0 = g$beta, tol = 1e-4, maxiter = 300)
      est <- ifelse(f$selected, f$beta, 0)[terms]
      add(paste0("PGEE-", v, " (", s, ")"), est, est != 0)
    }
  }
  if (has_glmnet) {
    fold <- sample(rep_len(1:5, max(d$id)))[d$id]
    gl <- glmnet::cv.glmnet(d$X, d$y, foldid = fold)
    for (s in c("min", "1se")) {
      est <- as.numeric(coef(gl, s = paste0("lambda.", s)))[-1]
      add(paste0("LASSO (", s, ")"), est, est != 0)
    }
  }
  do.call(rbind, out)
}

# --- Run -----------------------------------------------------------------------------------------
jobs <- expand.grid(rep = seq_len(R), k = seq_len(nrow(settings)))
cat(sprintf("%d settings x %d reps = %d jobs on %d cores\n", nrow(settings), R, nrow(jobs), cores))
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(jobs)), function(j) {
  k <- jobs$k[j]; st <- settings[k, ]
  set.seed(2027 * 1000 + j)                    # reproducible regardless of core count
  tryCatch({
    d <- gen_data(st$scen, st$n, st$rho)
    r <- fit_all(d)
    cbind(scen = st$scen, n = st$n, rho = st$rho, rep = jobs$rep[j], N = length(d$y), r)
  }, error = function(e) { message("job ", j, " failed: ", conditionMessage(e)); NULL })
}, mc.cores = cores, mc.preschedule = FALSE)
cat("Elapsed:", format(round(Sys.time() - t0, 1)), "\n")
nfail <- sum(vapply(res, is.null, TRUE)); if (nfail) cat(nfail, "jobs failed\n")
raw <- do.call(rbind, res)
raw$truth_player <- truth_player[raw$term]
raw$truth_play <- ifelse(raw$term == terms[pZ + het], het_play[raw$scen], raw$truth_player)
dir.create("output", showWarnings = FALSE)
saveRDS(raw, "output/sim_ics_raw.rds")

# --- Summaries -----------------------------------------------------------------------------------
# Selection is scored against the player-level truth on every term except W3, which is reported
# separately (it is null for the average player, non-null for the average play in scenario C).
strongZ <- "Z1"; weakZ <- "Z2"; nullZ <- paste0("Z", 3:pZ)
strongW <- "W1"; weakW <- "W2"; nullW <- paste0("W", setdiff(3:pW, het)); hetW <- paste0("W", het)
summ <- do.call(rbind, lapply(split(raw, list(raw$scen, raw$n, raw$rho, raw$method), drop = TRUE), function(x) {
  per_rep <- lapply(split(x, x$rep), function(r) {
    s <- setNames(r$sel, r$term); e <- setNames(r$est, r$term)
    c(Z_strong = s[[strongZ]], Z_weak = s[[weakZ]], Z_FP = sum(s[nullZ]),
      W_strong = s[[strongW]], W_weak = s[[weakW]], W_FP = sum(s[nullW]), W3_sel = s[[hetW]],
      exact = all(s[c(strongZ, weakZ, strongW, weakW)]) && !any(s[c(nullZ, nullW)]),
      W3_est = e[[hetW]],
      mse_player = sum((r$est - r$truth_player)^2), mse_play = sum((r$est - r$truth_play)^2))
  })
  pr <- do.call(rbind, per_rep)
  data.frame(scen = x$scen[1], n = x$n[1], rho = x$rho[1], method = x$method[1], reps = nrow(pr),
             t(round(colMeans(pr), 3)), W3_truth_play = round(het_play[[x$scen[1]]], 3))
}))
summ <- summ[order(summ$scen, summ$n, summ$rho, summ$method), ]
rownames(summ) <- NULL
write.csv(summ, "output/sim_ics_summary.csv", row.names = FALSE)

cat("\nColumns: Z_/W_strong, Z_/W_weak = selection rate of the 0.5 and 0.15 effects;",
    "Z_FP (of", length(nullZ), "), W_FP (of", length(nullW), ") = mean false positives;",
    "W3_sel/W3_est = selection rate and mean estimate of the heterogeneous slope;",
    "exact = right model on all terms but W3; mse_* = summed squared error vs each truth.\n")
for (k in seq_len(nrow(settings))) {
  st <- settings[k, ]
  cat(sprintf("\n=== Scenario %s, n = %d, rho = %.2f (W3 play-level truth %.3f) ===\n", st$scen, st$n, st$rho, het_play[[st$scen]]))
  print(summ[summ$scen == st$scen & summ$n == st$n & summ$rho == st$rho, -(1:3)], row.names = FALSE)
}

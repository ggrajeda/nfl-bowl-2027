# Exploratory: full-data PGEE (pgee_fast.R) vs GEE vs LASSO on one play-level set,
# with player-grouped CV for lambda and stability selection over half-samples of players.
# Usage: Rscript analysis/explore_pgee_full.R <set index>
suppressMessages({library(data.table); library(glmnet)}); source("analysis/pgee_fast.R")
k <- as.integer(commandArgs(TRUE)[1]); set.seed(2027 + k)
sets <- readRDS("output/playlevel_sets.rds"); nm <- names(sets)[k]; S <- sets[[k]]; D <- S$d
vars <- c(S$unpen, S$pen); X <- as.matrix(D[, vars]); y <- D$y; id <- D$id; pen <- vars %in% S$pen
lambdas <- exp(seq(log(0.003), log(0.3), length.out = 12)); B <- 50
fit <- function(...) pgee_fast(..., family = S$family, pen = pen, tol = 1e-4, maxiter = 300)
cat(sprintf("== %s | %d players, %d plays, p = %d penalized\n", nm, uniqueN(id), nrow(D), sum(pen)))
res <- data.table(term = S$pen)
for (cs in c("independence", "exchangeable")) {
  s <- substr(cs, 1, 3); t0 <- Sys.time()
  g0 <- fit(X, y, id, corstr = cs, lambda = 0)
  cv <- cv_pgee(X, y, id, lambdas, K = 5, family = S$family, corstr = cs, pen = pen, tol = 1e-4, maxiter = 300)
  path <- lapply(lambdas, function(l) fit(X, y, id, corstr = cs, lambda = l, beta0 = g0$beta))
  nsel <- sapply(path, function(f) sum(f$selected[S$pen]))
  fm <- path[[which(lambdas == cv$lambda_min)]]; f1 <- path[[which(lambdas == cv$lambda_1se)]]
  ids <- unique(id); freq <- numeric(length(S$pen))
  for (b in seq_len(B)) { keep <- id %in% sample(ids, length(ids) %/% 2)
    freq <- freq + fit(X[keep, ], y[keep], id[keep], corstr = cs, lambda = cv$lambda_1se)$selected[S$pen] }
  res[, paste0("gee_", s) := g0$beta[S$pen]]; res[, paste0("gee_z_", s) := (g0$beta / g0$se)[S$pen]]
  res[, paste0("pgee_min_", s) := fm$beta[S$pen]]; res[, paste0("pgee_1se_", s) := f1$beta[S$pen]]
  res[, paste0("pgee_z_", s) := (f1$beta / f1$se)[S$pen]]; res[, paste0("stab_", s) := freq / B]
  cat(sprintf("%s: rho = %.3f; lambda min %.4f / 1se %.4f; CV loss null-pen %.4f -> min %.4f; path sizes [%s]; all converged: %s (%.0f s)\n",
              cs, g0$rho, cv$lambda_min, cv$lambda_1se, cv$cvm[length(lambdas)], min(cv$cvm), paste(nsel, collapse = " "),
              all(sapply(path, `[[`, "converged")), as.numeric(Sys.time() - t0, units = "secs")))
}
ids <- unique(id); fold <- sample(rep_len(1:10, length(ids)))[match(id, ids)]
g <- cv.glmnet(X, y, family = S$family, foldid = fold, penalty.factor = as.numeric(pen))
res[, lasso_min := coef(g, s = "lambda.min")[-1, 1][S$pen]]; res[, lasso_1se := coef(g, s = "lambda.1se")[-1, 1][S$pen]]
num <- names(res)[-1]; res[, (num) := lapply(.SD, round, 3), .SDcols = num]
nz <- function(v) sum(abs(v) > 1e-3)
cat(sprintf("Kept of %d: GEE |z|>1.96 ind %d / exch %d; PGEE(min) ind %d / exch %d; PGEE(1se) ind %d / exch %d; stable (>=0.8) ind %d / exch %d; LASSO min %d / 1se %d\n",
    nrow(res), res[, sum(abs(gee_z_ind) > 1.96)], res[, sum(abs(gee_z_exc) > 1.96)], nz(res$pgee_min_ind), nz(res$pgee_min_exc),
    nz(res$pgee_1se_ind), nz(res$pgee_1se_exc), res[, sum(stab_ind >= 0.8)], res[, sum(stab_exc >= 0.8)], nz(res$lasso_min), nz(res$lasso_1se)))
options(width = 250)
print(res[abs(pgee_1se_ind) > 1e-3 | abs(pgee_1se_exc) > 1e-3 | stab_exc >= 0.5 | abs(gee_z_exc) > 2.5 | lasso_1se != 0][order(-stab_exc, -abs(pgee_1se_exc)),
          .(term, gee_exc, gee_z_exc, pgee_1se_ind, pgee_1se_exc, pgee_z_exc, stab_ind, stab_exc, lasso_1se)], nrows = 100)
fwrite(res, sprintf("output/explore_pgee_full_set%d.csv", k))

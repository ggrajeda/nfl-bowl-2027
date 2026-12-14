# run.R: PGEE on one analysis set, with GEE and the LASSO for comparison.
#
# For independence and exchangeable working correlation (see analyze_set in functions.R):
#   GEE with robust z-values, 5-fold CV over players, PGEE at the CV minimum and with the
#   one-SE rule, and stability over 50 half-samples of players.
# Plus the LASSO (glmnet), which ignores the clustering, with 10-fold CV over players.
#
# Run from the repository root (a few minutes per working correlation):
#   Rscript analysis/run.R receivers
#   Rscript analysis/run.R pass_rush
# Writes output/<set>_results.csv, one row per candidate covariate.
suppressMessages(library(glmnet))
source("analysis/functions.R")

name <- commandArgs(TRUE)[1]
if (is.na(name)) name <- "receivers"
S <- readRDS("output/analysis_sets.rds")[[name]]
if (is.null(S)) stop("set must be 'receivers' or 'pass_rush'")
set.seed(2027)
cat(sprintf("== %s: %d players, %d plays, %d penalized covariates\n",
            name, length(unique(S$d$id)), nrow(S$d), length(S$pen)))

res <- data.frame(term = S$pen)
for (corstr in c("independence", "exchangeable")) {
  r <- analyze_set(S, corstr)
  names(r) <- paste0(names(r), "_", substr(corstr, 1, 3))      # e.g. pgee_1se_exc
  res <- cbind(res, r)
}

X <- as.matrix(S$d[, c(S$unpen, S$pen)]); players <- unique(S$d$id)
fold <- sample(rep_len(1:10, length(players)))[match(S$d$id, players)]
lasso <- cv.glmnet(X, S$d$y, family = S$family, foldid = fold,
                   penalty.factor = as.numeric(colnames(X) %in% S$pen))
res$lasso_min <- coef(lasso, s = "lambda.min")[S$pen, 1]
res$lasso_1se <- coef(lasso, s = "lambda.1se")[S$pen, 1]

num <- names(res)[-1]; res[num] <- lapply(res[num], round, 3)
write.csv(res, sprintf("output/%s_results.csv", name), row.names = FALSE)

cat(sprintf("\nCovariates kept, of %d:\n", length(S$pen)))
counts <- data.frame(
  independence = c(sum(abs(res$gee_z_ind) > 1.96), sum(res$pgee_1se_ind != 0), sum(res$stab_ind >= 0.8)),
  exchangeable = c(sum(abs(res$gee_z_exc) > 1.96), sum(res$pgee_1se_exc != 0), sum(res$stab_exc >= 0.8)),
  row.names = c("GEE |z| > 1.96", "PGEE (one-SE)", "PGEE stable (>= 80%)"))
print(counts)
cat(sprintf("LASSO (one-SE): %d\n", sum(res$lasso_1se != 0)))
cat("\nStable under exchangeable:", paste(res$term[res$stab_exc >= 0.8], collapse = ", "), "\n")
cat(sprintf("Wrote output/%s_results.csv\n", name))

# Check against the earlier results from pgee_fast.R (penalty times plays instead of players).
old_file <- c(receivers = "output/explore_pgee_full_set3.csv", pass_rush = "output/explore_pgee_full_set1.csv")[name]
if (file.exists(old_file)) {
  old <- read.csv(old_file)[, c("term", "pgee_1se_exc", "stab_exc")]
  both <- merge(res[, c("term", "pgee_1se_exc", "stab_exc")], old, by = "term", suffixes = c("", "_old"))
  cat(sprintf("\nCompared with pgee_fast.R (exchangeable): PGEE keeps %d now vs %d before, %d in both; stable %d vs %d, %d in both\n",
              sum(both$pgee_1se_exc != 0), sum(both$pgee_1se_exc_old != 0),
              sum(both$pgee_1se_exc != 0 & both$pgee_1se_exc_old != 0),
              sum(both$stab_exc >= 0.8), sum(both$stab_exc_old >= 0.8),
              sum(both$stab_exc >= 0.8 & both$stab_exc_old >= 0.8)))
  diff <- both$term[(both$stab_exc >= 0.8) != (both$stab_exc_old >= 0.8)]
  if (length(diff)) cat("Stable in only one of the two:", paste(diff, collapse = ", "), "\n")
}

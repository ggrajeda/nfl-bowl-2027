# Exploratory: PGEE vs GEE vs LASSO on one play-level set from explore_playlevel.R.
# Usage: Rscript analysis/explore_pgee_playlevel.R <set index> [max snaps per player = 60]
suppressMessages({library(data.table); library(glmnet); library(geepack); library(PGEE)})
a <- commandArgs(TRUE); k <- as.integer(a[1]); cap <- if (length(a) > 1) as.integer(a[2]) else 60L
set.seed(2027)
sets <- readRDS("output/playlevel_sets.rds"); nm <- names(sets)[k]; S <- sets[[k]]
d <- as.data.table(S$d); d <- d[, .SD[sort(sample(.N, min(.N, cap)))], by = id]; d <- as.data.frame(d)
fam <- if (S$family == "binomial") binomial() else gaussian()
vars <- c(S$unpen, S$pen); form <- reformulate(vars, "y"); pindex <- seq_len(1 + length(S$unpen))
cat(sprintf("== %s | %d players, %d plays (cap %d), p = %d penalized\n", nm, uniqueN(d$id), nrow(d), cap, length(S$pen)))
quiet <- function(e) { capture.output(v <- e); invisible(v) }
grid <- c(0.01, 0.02, 0.035, 0.05, 0.075, 0.10, 0.15, 0.25)
t0 <- Sys.time()
quiet(cv <- CVfit(form, id = id, data = d, family = fam, scale.fix = S$family == "binomial", scale.value = 1, fold = 4,
                  lambda.vec = grid, pindex = pindex, eps = 1e-6, maxiter = 30, tol = 1e-3))
cat(sprintf("CV lambda = %.3f of grid [%s] (%.0f s)\n", cv$lam.opt, paste(grid, collapse = " "), as.numeric(Sys.time() - t0, units = "secs")))
res <- data.table(term = S$pen)
for (cs in c("independence", "exchangeable")) {
  quiet(pg <- PGEE(form, id = id, data = d, family = fam, corstr = cs, scale.fix = S$family == "binomial", scale.value = 1,
                   lambda = cv$lam.opt, pindex = pindex, eps = 1e-6, maxiter = 30, tol = 1e-3))
  sp <- summary(pg)$coefficients
  ge <- summary(geeglm(form, id = id, data = d, family = fam, corstr = cs))$coefficients
  s <- substr(cs, 1, 3)
  res[, paste0("pgee_", s) := sp[S$pen, "Estimate"]]; res[, paste0("pgee_z_", s) := sp[S$pen, "Robust z"]]
  res[, paste0("gee_", s) := ge[S$pen, "Estimate"]]; res[, paste0("gee_z_", s) := ge[S$pen, "Estimate"] / ge[S$pen, "Std.err"]]
}
ids <- unique(d$id); fold <- sample(rep_len(1:10, length(ids)))[match(d$id, ids)]
g <- cv.glmnet(as.matrix(d[, vars]), d$y, family = S$family, foldid = fold,
               penalty.factor = c(rep(0, length(S$unpen)), rep(1, length(S$pen))))
res[, lasso_min := coef(g, s = "lambda.min")[-1, 1][S$pen]]; res[, lasso_1se := coef(g, s = "lambda.1se")[-1, 1][S$pen]]
num <- names(res)[-1]; res[, (num) := lapply(.SD, round, 3), .SDcols = num]
cat(sprintf("Selected: PGEE ind %d, PGEE exch %d, GEE |z|>1.96 ind %d / exch %d, LASSO min %d / 1se %d (of %d)\n",
            res[, sum(abs(pgee_ind) > 1e-3)], res[, sum(abs(pgee_exc) > 1e-3)], res[, sum(abs(gee_z_ind) > 1.96)],
            res[, sum(abs(gee_z_exc) > 1.96)], res[, sum(lasso_min != 0)], res[, sum(lasso_1se != 0)], nrow(res)))
options(width = 220)
print(res[abs(pgee_ind) > 1e-3 | abs(pgee_exc) > 1e-3 | abs(gee_z_exc) > 1.96 | lasso_1se != 0][order(-abs(pgee_exc))], nrows = 100)
fwrite(res, sprintf("output/explore_pgee_playlevel_set%d.csv", k))

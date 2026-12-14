# run_analysis.R: the whole receiver analysis in one go. From the repository root:
#   Rscript run_analysis.R
# PGEE (independence and exchangeable) + LASSO -> output/receivers_results.csv,
# prints the numbers for the slides, then makes all figures (analysis/figures.R).
# Takes about 8 minutes.
suppressMessages(library(glmnet))
source("analysis/functions.R")
S <- readRDS("output/analysis_sets.rds")$receivers
set.seed(2027)

# ---- 1. Fits ----
res_ind <- analyze_set(S, "independence")
res_exc <- analyze_set(S, "exchangeable")
res <- cbind(term = S$pen,
             setNames(res_ind, paste0(names(res_ind), "_ind")),
             setNames(res_exc, paste0(names(res_exc), "_exc")))

# LASSO for comparison (ignores clustering), 10-fold CV over players
X <- as.matrix(S$d[, c(S$unpen, S$pen)]); players <- unique(S$d$id)
fold <- sample(rep_len(1:10, length(players)))[match(S$d$id, players)]
lasso <- cv.glmnet(X, S$d$y, family = S$family, foldid = fold,
                   penalty.factor = as.numeric(colnames(X) %in% S$pen))
res$lasso_min <- coef(lasso, s = "lambda.min")[S$pen, 1]
res$lasso_1se <- coef(lasso, s = "lambda.1se")[S$pen, 1]

num <- names(res)[-1]; res[num] <- lapply(res[num], round, 3)
write.csv(res, "output/receivers_results.csv", row.names = FALSE)

# ---- 2. Numbers for the slides ----
cat("\nCovariates kept (of 51):\n")
counts <- data.frame(
  independence = c(sum(abs(res$gee_z_ind) > 1.96, na.rm = TRUE), sum(res$pgee_min_ind != 0),
                   sum(res$pgee_1se_ind != 0), sum(res$stab_ind >= 0.8)),
  exchangeable = c(sum(abs(res$gee_z_exc) > 1.96, na.rm = TRUE), sum(res$pgee_min_exc != 0),
                   sum(res$pgee_1se_exc != 0), sum(res$stab_exc >= 0.8)),
  row.names = c("GEE |z| > 1.96", "PGEE (CV min)", "PGEE (one-SE)", "Stable (>= 80%)"))
print(counts)
cat(sprintf("LASSO (one-SE): %d\n", sum(res$lasso_1se != 0)))

stable_ind <- res$term[res$stab_ind >= 0.8]
stable_exc <- res$term[res$stab_exc >= 0.8]
cat("\nStable, independence:", paste(stable_ind, collapse = ", "), "\n")
cat("Stable, exchangeable:", paste(stable_exc, collapse = ", "), "\n")
cat("Stable in only one:", paste(setdiff(union(stable_ind, stable_exc), intersect(stable_ind, stable_exc)),
                                 collapse = ", "), "\n\n")

tab <- res[res$stab_exc >= 0.8, c("term", "gee_exc", "gee_z_exc", "pgee_1se_exc", "stab_exc")]
print(tab[order(-abs(tab$pgee_1se_exc)), ], row.names = FALSE)

classes <- list(
  "Player"          = c("weight", "height", "log_pick"),
  "Route"           = c("rt_go", "rt_hitch", "rt_cross", "rt_in", "rt_post", "rt_out", "rt_corner", "rt_slant"),
  "Pre-throw"       = c("cushion", "in_motion", "t_throw", "max_s_pre"),
  "Early movement"  = c("s0", "d05", "d05_10", "d10_15", "max_a_1s"),
  "Down & distance" = c("down2", "down3", "down4", "ytg", "long_ytg"),
  "Field & clock"   = c("yds_to_goal", "red_zone", "qtr2", "qtr3", "qtr4", "two_min", "clock_left"),
  "Game state"      = c("home", "score_diff", "win_prob", "ep"),
  "Workload"        = c("snap_no", "week", "experience"),
  "Offense setup"   = c("f_shotgun", "f_empty", "f_pistol", "f_iform", "r_3x1", "r_2x1", "r_3x2"),
  "Coverage"        = c("man", "cov0", "cov2", "cov4", "cov6"))
stopifnot(setequal(unlist(classes), res$term))
by_class <- do.call(rbind, lapply(names(classes), function(k) {
  r <- res[res$term %in% classes[[k]], ]
  data.frame(class = k, size = nrow(r),
             kept_ind = sum(r$pgee_1se_ind != 0), stable_ind = sum(r$stab_ind >= 0.8),
             kept_exc = sum(r$pgee_1se_exc != 0), stable_exc = sum(r$stab_exc >= 0.8),
             stable_terms_exc = paste(r$term[r$stab_exc >= 0.8], collapse = ", "))
}))
cat("\n"); print(by_class, row.names = FALSE)
write.csv(by_class, "output/receivers_by_class.csv", row.names = FALSE)

# ---- 3. Figures ----
source("analysis/figures.R")

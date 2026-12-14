# Exploratory screen: for each (position group, outcome), how much between-player
# signal is there, how much do standard Combine numbers explain, and do Combine
# tracking features add anything out of sample (player-level, repeated 10-fold CV)?
# Run from the repository root: Rscript analysis/explore_screen.R
suppressMessages({library(data.table); library(lme4); library(glmnet)})
source("analysis/explore_features.R")
set.seed(2027)
min_snaps <- 50

players <- fread(file.path(data_dir, "players.csv"))
combine <- fread(file.path(data_dir, "combine_results.csv"))
games   <- fread(file.path(data_dir, "games.csv"))
pp <- fread(file.path(data_dir, "player_play.csv"))
pp <- merge(pp, games[season_type != "PRE", .(game_id, season, week)], by = "game_id")
pp <- merge(pp, fread("output/play_tracking_outcomes.csv"), by = c("game_id", "play_id", "nfl_id"))
pp <- merge(pp, combine[, .(nfl_id, combine_position)], by = "nfl_id")
pp[, `:=`(late_down = as.integer(down >= 3), ytg = pmin(yards_to_go, 20),
          man = as.integer(team_coverage_man_zone == "MAN_COVERAGE"))]

base <- merge(combine[, .(nfl_id, combine_weight, combine_height, forty, ten_yd_split)],
              players[, .(nfl_id, draft_overall_pick)], by = "nfl_id")
base[, `:=`(undrafted = as.integer(is.na(draft_overall_pick)),
            log_pick = log(fifelse(is.na(draft_overall_pick), 260L, draft_overall_pick)))]
base[, draft_overall_pick := NULL]
athl_vars <- c("combine_weight", "combine_height", "forty", "ten_yd_split")
if (nzchar(Sys.getenv("NO_TIMES"))) athl_vars <- athl_vars[1:2]  # drop official times (17% missing)
base_vars <- c(athl_vars, "log_pick", "undrafted")

r2cv <- function(y, yhat) 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)
cv_compare <- function(y, B, X, reps = 20, k = 10) {
  n <- length(y); out <- matrix(NA, reps, 3)
  for (r in seq_len(reps)) {
    fold <- sample(rep_len(seq_len(k), n)); p0 <- p1 <- p2 <- numeric(n)
    for (j in seq_len(k)) {
      tr <- fold != j; te <- !tr
      p0[te] <- mean(y[tr])
      p1[te] <- cbind(1, B[te, , drop = FALSE]) %*% coef(lm.fit(cbind(1, B[tr, ]), y[tr]))
      g <- cv.glmnet(cbind(B, X)[tr, ], y[tr], nfolds = 5,
                     penalty.factor = c(rep(0, ncol(B)), rep(1, ncol(X))))
      p2[te] <- predict(g, cbind(B, X)[te, , drop = FALSE], s = "lambda.min")
    }
    out[r, ] <- c(r2cv(y, p1), r2cv(y, p2), 1 - sum((y - p2)^2) / sum((y - p1)^2))
  }
  colMeans(out)
}

screen <- function(group, label, d, y, context) {
  d <- d[!is.na(get(y))]
  d[, yy := as.numeric(get(y))]
  d <- d[complete.cases(d[, all.vars(context), with = FALSE])]
  d <- d[, if (.N >= min_snaps) .SD, by = nfl_id]
  v0 <- as.data.frame(VarCorr(lmer(yy ~ 1 + (1 | nfl_id), d)))$vcov
  m1 <- lmer(update(context, yy ~ . + (1 | nfl_id)), d)
  v1 <- as.data.frame(VarCorr(m1))$vcov
  # player-level target: mean context-adjusted residual, in play-level SD units
  d[, res := yy - predict(m1, re.form = NA)]
  pl <- d[, .(target = mean(res) / sd(d$yy), m = .N), by = nfl_id]
  rel <- v1[1] / (v1[1] + v1[2] / median(pl$m))
  X <- merge(pl, base, by = "nfl_id"); X <- merge(X, FEATS[[group]], by = "nfl_id")
  X <- X[complete.cases(X[, base_vars, with = FALSE])]
  fv <- setdiff(names(FEATS[[group]]), "nfl_id")
  Xf <- as.matrix(X[, fv, with = FALSE])
  for (j in seq_len(ncol(Xf))) Xf[is.na(Xf[, j]), j] <- median(Xf[, j], na.rm = TRUE)
  Xf <- scale(Xf); B <- scale(as.matrix(X[, base_vars, with = FALSE])); t <- X$target
  B <- B[, apply(B, 2, function(z) all(is.finite(z))), drop = FALSE]
  A <- B[, intersect(colnames(B), athl_vars), drop = FALSE]
  cv <- cv_compare(t, B, Xf)
  # partial correlation of each tracking feature with the target given the baseline
  rt <- resid(lm(t ~ B)); pc <- apply(Xf, 2, function(z) cor(rt, resid(lm(z ~ B))))
  pv <- 2 * pt(-abs(pc * sqrt((nrow(B) - ncol(B) - 2) / (1 - pc^2))), nrow(B) - ncol(B) - 2)
  q <- p.adjust(pv, "BH"); o <- order(pv)[1:3]
  list(row = data.table(group, outcome = label, players = nrow(X), plays = sum(X$m), med_m = median(X$m),
                  icc = v0[1] / sum(v0), icc_adj = v1[1] / sum(v1), reliab = rel,
                  r2_athl = summary(lm(t ~ A))$adj.r.squared, r2_base = summary(lm(t ~ B))$adj.r.squared,
                  cv_base = cv[1], cv_plus = cv[2], cv_gain = cv[3],
                  n_q10 = sum(q < 0.10), min_q = min(q),
                  top = paste(sprintf("%s (%+.2f)", colnames(Xf)[o], pc[o]), collapse = "; ")),
       base = data.table(group, outcome = label, term = colnames(B), t(sapply(colnames(B), function(v)
         summary(lm(t ~ B))$coefficients[paste0("B", v), c(1, 3)]))))
}

FEATS <- sapply(c("DL", "WR", "DB", "OL"), build_features, simplify = FALSE)
dl <- pp[combine_position == "DL" & lined_up_position %in% c("EDGE", "INTERIOR_LINE") & !is.na(player_get_off)]
dl[, edge := as.integer(lined_up_position == "EDGE")]
wr <- pp[combine_position == "WR" & lined_up_position %in% c("WR", "SLOT_WR") & !is.na(route_ran) & route_ran != ""]
wr[, slot := as.integer(lined_up_position == "SLOT_WR")]
db <- pp[combine_position == "DB" & lined_up_position %in% c("CB", "SLOT_CB", "HIGH_SAFETY") & !is.na(coverage_assignment)]
db[, `:=`(pos = lined_up_position, man_asg = as.integer(coverage_assignment == "MAN"))]
ol <- pp[combine_position == "OL" & lined_up_position %in% c("T", "G", "C") & !is.na(dropback_duration)]
ol[, pos := lined_up_position]

c_dl <- ~ edge + late_down + ytg + blitzing
c_wr <- ~ route_ran + slot + late_down + ytg + man
c_go <- ~ slot + late_down + ytg + man
c_db <- ~ pos + man_asg + late_down + ytg
c_ol <- ~ pos + late_down + ytg
jobs <- list(
  list("DL", "get-off (provided)",            dl, "player_get_off", c_dl),
  list("DL", "time to 1 yd",                  dl, "t_1yd", c_dl),
  list("DL", "distance at 1.0 s",             dl, "d10", c_dl),
  list("DL", "speed at 1.0 s",                dl, "s10", c_dl),
  list("DL", "max speed, first 2 s",          dl, "max_s_2s", c_dl),
  list("DL", "max accel, first 1 s",          dl, "max_a_1s", c_dl),
  list("WR", "separation (provided)",         wr, "separation_at_pass_forward", c_wr),
  list("WR", "distance at 1.0 s (release)",   wr, "d10", c_wr),
  list("WR", "max speed, first 2 s",          wr, "max_s_2s", c_wr),
  list("WR", "max speed, all routes",         wr, "max_s", c_wr),
  list("WR", "max speed, GO routes",          wr[route_ran == "GO"], "max_s", c_go),
  list("DB", "cushion (provided)",            db[!is.na(cushion)], "cushion", c_db),
  list("DB", "cushion, man assignment",       db[man_asg == 1], "cushion", ~ pos + late_down + ytg),
  list("DB", "max speed in play",             db, "max_s", c_db),
  list("DB", "max speed after throw",         db, "max_s_post_throw", c_db),
  list("DB", "max speed, man assignment",     db[man_asg == 1], "max_s", ~ pos + late_down + ytg),
  list("OL", "distance at 1.0 s (pass set)",  ol, "d10", c_ol),
  list("OL", "peak pressure prob allowed",    ol, "peak_pressure_probability_allowed", c_ol))
res <- lapply(jobs, function(j) { cat(j[[1]], j[[2]], "\n"); screen(j[[1]], j[[2]], copy(j[[3]]), j[[4]], j[[5]]) })
tab <- rbindlist(lapply(res, `[[`, "row")); bt <- rbindlist(lapply(res, `[[`, "base"))
num <- names(tab)[sapply(tab, is.double)]; tab[, (num) := lapply(.SD, round, 3), .SDcols = num]
options(width = 250); print(tab[, !"top"]); print(tab[, .(group, outcome, top)])
bw <- dcast(bt, group + outcome ~ term, value.var = "t value"); print(bw[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)])
sfx <- if (nzchar(Sys.getenv("NO_TIMES"))) "_notimes" else ""
fwrite(tab, sprintf("output/explore_screen%s.csv", sfx)); fwrite(bt, sprintf("output/explore_screen_baseline%s.csv", sfx))

# First-pass comparison of penalized GEE (PGEE, SCAD) and unpenalized GEE
# for defensive linemen. Outcome: player_get_off on pass-rush snaps.
# Penalized covariates: crude Combine tracking summaries (40-yard dash + DL drills).
#
# Run from the repository root:  Rscript analysis/pgee_vs_gee.R
#
# PGEE was archived on CRAN (2026-04-30); install it with
# install.packages("https://cran.r-project.org/src/contrib/Archive/PGEE/PGEE_1.5.tar.gz",
#                  repos = NULL, type = "source")

suppressMessages({
  library(data.table)
  library(geepack)
  library(PGEE)
})
set.seed(2027)

data_dir  <- "nfl-big-data-bowl-2027"
min_snaps <- 20
# Cap on snaps per player (random subsample). The PGEE package is pure R and
# slows sharply with cluster size: one fit takes ~10 s at 60 snaps per player,
# ~50 s at 120, and is impractical on the full data (up to ~1,500 per player).
# Both PGEE and GEE are fitted to the same capped data. Override with MAX_SNAPS.
max_snaps <- as.numeric(Sys.getenv("MAX_SNAPS", "60"))

# ---------------------------------------------------------------- features --
ct <- fread(file.path(data_dir, "combine_tracking.csv"))[entity_type == "PLAYER"]
setorder(ct, event_id, time)

# 40-yard dash: one row per attempt, then average attempts within player.
# Time zero is the first tracked frame (the trace starts as the player moves).
forty_one <- function(x, y, s, a) {
  t  <- (seq_along(s) - 1) / 10
  d  <- sqrt((x - x[1])^2 + (y - y[1])^2)
  tt <- function(yd) if (max(d) >= yd) approx(d, t, yd, ties = "ordered")$y else NA_real_
  vmax <- max(s)
  list(f40_t5 = tt(5), f40_t10 = tt(10), f40_t20 = tt(20),
       f40_s_1s = s[11], f40_s_2s = s[21],
       f40_max_s = vmax, f40_max_a = max(a),
       f40_t_90pct = t[which(s >= 0.9 * vmax)[1]])
}
f40 <- ct[drill_type == "FORTY_YARD_DASH",
          forty_one(x, y, s, a), by = .(nfl_id, event_id)]
f40 <- f40[, lapply(.SD, mean, na.rm = TRUE), by = nfl_id, .SDcols = patterns("^f40_")]

# DL drills: peak speed, peak acceleration, mean speed for the six common drills.
dl_drills <- c(PASS_RUSH_DRILL = "rush", RUN_THE_HOOP_DRILL = "hoop",
               BODY_CONTROL_DRILL = "body", RUN_AND_CLUB_DRILL = "club",
               FOUR_BAG_AGILITY_DRILL = "bag",
               FRONT_START_WAVE_DRILL_AND_LATERAL_REACTION = "wave")
dl <- ct[drill_type == "SKILL_DRILLS_DL" & drill_name %in% names(dl_drills),
         .(max_s = max(s), max_a = max(a), mean_s = mean(s)),
         by = .(nfl_id, event_id, drill = dl_drills[drill_name])]
dl <- dl[, lapply(.SD, mean), by = .(nfl_id, drill), .SDcols = c("max_s", "max_a", "mean_s")]
dl <- dcast(dl, nfl_id ~ drill, value.var = c("max_s", "max_a", "mean_s"))
setnames(dl, names(dl)[-1], paste0("dl_", sub("^(.*)_([a-z]+)$", "\\2_\\1", names(dl)[-1])))

feats <- merge(f40, dl, by = "nfl_id")
pen_vars <- setdiff(names(feats), "nfl_id")

# ------------------------------------------------------------------ plays --
players <- fread(file.path(data_dir, "players.csv"))
combine <- fread(file.path(data_dir, "combine_results.csv"))
games   <- fread(file.path(data_dir, "games.csv"))
pp <- fread(file.path(data_dir, "player_play.csv"),
            select = c("game_id", "play_id", "nfl_id", "lined_up_position",
                       "player_get_off", "down", "yards_to_go", "blitzing"))

d <- pp[lined_up_position %in% c("EDGE", "INTERIOR_LINE") & !is.na(player_get_off)]
d <- merge(d, games[season_type != "PRE", .(game_id, season, week)], by = "game_id")
d <- merge(d, combine[combine_position == "DL", .(nfl_id, combine_weight)], by = "nfl_id")
d <- merge(d, players[, .(nfl_id, display_name, draft_year, draft_overall_pick)], by = "nfl_id")
d <- merge(d, feats, by = "nfl_id")

d[, `:=`(edge       = as.integer(lined_up_position == "EDGE"),
         late_down  = as.integer(down >= 3),
         experience = season - draft_year,
         undrafted  = as.integer(is.na(draft_overall_pick)),
         # undrafted players get the pick after the last one in a 7-round draft
         log_pick   = log(fifelse(is.na(draft_overall_pick), 260L, draft_overall_pick)))]
unpen_vars <- c("edge", "late_down", "yards_to_go", "experience",
                "combine_weight", "log_pick", "undrafted")

d <- d[complete.cases(d[, c(pen_vars, unpen_vars), with = FALSE])]
d <- d[, if (.N >= min_snaps) .SD, by = nfl_id]
if (is.finite(max_snaps)) d <- d[, .SD[sample(.N, min(.N, max_snaps))], by = nfl_id]
setorder(d, nfl_id, season, week, game_id, play_id)

# Standardize: outcome and all covariates on SD units (features at player level).
pl <- unique(d[, c("nfl_id", pen_vars), with = FALSE])
for (v in pen_vars) d[, (v) := (get(v) - mean(pl[[v]])) / sd(pl[[v]])]
for (v in c("yards_to_go", "combine_weight", "log_pick")) d[, (v) := as.numeric(scale(get(v)))]
d[, y := as.numeric(scale(player_get_off))]
d[, id := as.integer(factor(nfl_id))]
d <- as.data.frame(d)

m <- table(d$id)
cat(sprintf("Cohort: %d players, %d snaps (per player: min %d, median %d, max %d); p = %d penalized, %d unpenalized\n",
            length(m), nrow(d), min(m), as.integer(median(m)), max(m),
            length(pen_vars), length(unpen_vars)))

# ------------------------------------------------------------------- fits --
form <- reformulate(c(unpen_vars, pen_vars), "y")
pindex <- seq_len(1 + length(unpen_vars))   # intercept + unpenalized: not penalized

quiet <- function(expr) { capture.output(val <- expr); invisible(val) }  # PGEE prints its starting values

t0 <- Sys.time()
lambda_grid <- c(0.05, 0.10, 0.20, 0.30, 0.50, 0.80)
quiet(cv <- CVfit(form, id = id, data = d, family = gaussian(), scale.fix = FALSE,
                  scale.value = 1, fold = 4, lambda.vec = lambda_grid,
                  pindex = pindex, eps = 1e-6, maxiter = 30, tol = 1e-3))
cat(sprintf("CV-selected lambda = %.2f (%.0f s)\n", cv$lam.opt,
            as.numeric(Sys.time() - t0, units = "secs")))

fit_pgee <- function(corstr)
  quiet(PGEE(form, id = id, data = d, family = gaussian(), corstr = corstr,
       scale.fix = FALSE, lambda = cv$lam.opt, pindex = pindex,
       eps = 1e-6, maxiter = 30, tol = 1e-3))
fit_gee <- function(corstr)
  geeglm(form, id = id, data = d, family = gaussian(), corstr = corstr)

res <- list()
for (cs in c("independence", "exchangeable")) {
  t0 <- Sys.time(); pg <- fit_pgee(cs); t1 <- Sys.time(); ge <- fit_gee(cs)
  cat(sprintf("%s: PGEE %.0f s, GEE %.0f s\n", cs,
              as.numeric(t1 - t0, units = "secs"), as.numeric(Sys.time() - t1, units = "secs")))
  sp <- summary(pg)$coefficients; sg <- summary(ge)$coefficients
  res[[cs]] <- data.table(term = rownames(sp), corstr = cs,
                          pgee = sp[, "Estimate"], pgee_z = sp[, "Robust z"],
                          gee = sg[, "Estimate"], gee_z = sg[, "Estimate"] / sg[, "Std.err"])
}
res <- rbindlist(res)
res[, penalized := term %in% pen_vars]
res[, selected := abs(pgee) > 1e-3]   # PGEE's convention for a nonzero coefficient

wide <- dcast(res, term + penalized ~ corstr, value.var = c("pgee", "gee", "gee_z", "selected"))
wide <- wide[match(c("(Intercept)", unpen_vars, pen_vars), term)]
num <- names(wide)[sapply(wide, is.numeric)]
wide[, (num) := lapply(.SD, round, 3), .SDcols = num]

cat("\nCoefficients (outcome and covariates in SD units; lower get-off = faster)\n")
print(wide[, .(term, pen = penalized,
               pgee_ind = pgee_independence, gee_ind = gee_independence, gee_z_ind = gee_z_independence,
               pgee_exch = pgee_exchangeable, gee_exch = gee_exchangeable, gee_z_exch = gee_z_exchangeable)],
      nrows = 100)

cat("\nPenalized features kept by PGEE:\n")
for (cs in c("independence", "exchangeable"))
  cat(sprintf("  %-13s %d of %d: %s\n", cs, res[corstr == cs & penalized, sum(selected)],
              length(pen_vars), paste(res[corstr == cs & penalized & selected, term], collapse = ", ")))
cat(sprintf("Unpenalized GEE: |z| > 1.96 for %d (independence) and %d (exchangeable) of %d penalized features\n",
            res[corstr == "independence" & penalized, sum(abs(gee_z) > 1.96)],
            res[corstr == "exchangeable" & penalized, sum(abs(gee_z) > 1.96)], length(pen_vars)))

dir.create("output", showWarnings = FALSE)
fwrite(wide, "output/pgee_vs_gee_coefficients.csv")

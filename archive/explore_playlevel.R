# Exploratory: play-level (within-player-varying) candidate covariates.
# Builds four analysis sets and screens each with a player-grouped-CV LASSO and
# an independence GEE. Saves the sets to output/playlevel_sets.rds for PGEE runs.
# Run from the repository root: Rscript analysis/explore_playlevel.R
suppressMessages({library(data.table); library(glmnet); library(geepack)})
set.seed(2027); data_dir <- "nfl-big-data-bowl-2027"
games <- fread(file.path(data_dir, "games.csv")); combine <- fread(file.path(data_dir, "combine_results.csv"))
players <- fread(file.path(data_dir, "players.csv"))
pp <- fread(file.path(data_dir, "player_play.csv"))
pp <- merge(pp, games[season_type != "PRE", .(game_id, season, week, home_team_abbr)], by = "game_id")
pp <- pp[play_nullified_by_penalty == "N" & down %in% 1:4]
setorder(pp, nfl_id, game_id, play_id)
pp[, snap_no := seq_len(.N), by = .(nfl_id, game_id)]                 # player's nth snap of the game (fatigue proxy)
pp <- merge(pp, fread("output/play_tracking_outcomes.csv"), by = c("game_id", "play_id", "nfl_id"))
pp <- merge(pp, combine[, .(nfl_id, combine_weight, combine_height)], by = "nfl_id")
pp <- merge(pp, players[, .(nfl_id, draft_year, draft_overall_pick)], by = "nfl_id")
clock <- as.numeric(sub(":.*", "", pp$game_clock)) * 60 + as.numeric(sub(".*:", "", pp$game_clock))
home <- pp$team_abbr == pp$home_team_abbr
pp[, `:=`(
  down2 = as.integer(down == 2), down3 = as.integer(down == 3), down4 = as.integer(down == 4),
  ytg = pmin(yards_to_go, 20), long_ytg = as.integer(yards_to_go >= 8),
  yds_to_goal = fifelse(yardline_side == possession_team, 100 - yardline_number, yardline_number),
  qtr2 = as.integer(quarter == 2), qtr3 = as.integer(quarter == 3), qtr4 = as.integer(quarter >= 4),
  two_min = as.integer(quarter %in% c(2, 4) & clock <= 120), clock_left = clock / 60,
  home = as.integer(home),
  score_diff = pmax(pmin(fifelse(home, pre_snap_home_score - pre_snap_visitor_score,
                                 pre_snap_visitor_score - pre_snap_home_score), 21), -21),
  win_prob = fifelse(home, pre_snap_home_team_win_probability, pre_snap_visitor_team_win_probability),
  ep = expected_points, snap_no = pmin(snap_no, 70), week = pmin(week, 18), experience = season - draft_year,
  f_shotgun = as.integer(offense_formation == "SHOTGUN"), f_empty = as.integer(offense_formation == "EMPTY"),
  f_pistol = as.integer(offense_formation == "PISTOL"), f_iform = as.integer(offense_formation %in% c("I_FORM", "JUMBO")),
  r_3x1 = as.integer(receiver_alignment == "3x1"), r_2x1 = as.integer(receiver_alignment == "2x1"),
  r_3x2 = as.integer(receiver_alignment == "3x2"),
  man = as.integer(team_coverage_man_zone == "MAN_COVERAGE"),
  cov0 = as.integer(team_coverage_type == "COVER_0_MAN"), cov2 = as.integer(team_coverage_type == "COVER_2_ZONE"),
  cov4 = as.integer(team_coverage_type == "COVER_4_ZONE"), cov6 = as.integer(team_coverage_type == "COVER_6_ZONE"),
  blitz = as.integer(blitzing), weight = combine_weight, height = combine_height,
  log_pick = log(fifelse(is.na(draft_overall_pick), 260L, draft_overall_pick)))]
pp[yds_to_goal == 50 & is.na(yds_to_goal), yds_to_goal := 50]
pp[, red_zone := as.integer(yds_to_goal <= 20)]
situ <- c("down2", "down3", "down4", "ytg", "long_ytg", "yds_to_goal", "red_zone", "qtr2", "qtr3", "qtr4", "two_min",
          "clock_left", "home", "score_diff", "win_prob", "ep", "snap_no", "week", "experience",
          "f_shotgun", "f_empty", "f_pistol", "f_iform", "r_3x1", "r_2x1", "r_3x2", "man", "cov0", "cov2", "cov4", "cov6")
plyr <- c("weight", "height", "log_pick")
# Early-movement kinematics as non-overlapping pieces: speed at the snap, distance covered in
# each half second, time to displace one yard, peak acceleration in the first second.
pp[, `:=`(d05_10 = d10 - d05, d10_15 = d15 - d10)]
kin  <- c("s0", "d05", "d05_10", "d10_15", "t_1yd", "max_a_1s")

mk <- function(d, y, family, unpen, pen, min_snaps = 50) {
  d <- d[complete.cases(d[, c(y, unpen, pen), with = FALSE])]
  d <- d[, if (.N >= min_snaps) .SD, by = nfl_id]
  setorder(d, nfl_id, game_id, play_id)
  out <- d[, c("nfl_id", "game_id", "play_id", y, unpen, pen), with = FALSE]; setnames(out, y, "y")
  for (v in c(unpen, pen)) set(out, j = v, value = as.numeric(scale(as.numeric(out[[v]]))))
  if (family == "gaussian") out[, y := as.numeric(scale(y))] else out[, y := as.integer(y)]
  out[, id := as.integer(factor(nfl_id))]
  list(d = as.data.frame(out), family = family, unpen = unpen, pen = pen)
}
# For linemen `blitzing` just marks "rushed the passer" (TRUE on all but ~30 snaps with a get-off),
# so it is a filter here, not a covariate.
dl <- pp[lined_up_position %in% c("EDGE", "INTERIOR_LINE") & !is.na(player_get_off) & blitzing %in% TRUE]
dl[, `:=`(edge = as.integer(lined_up_position == "EDGE"), get_off = player_get_off)]
rush <- dl[pass_result != ""]; rush[, pressure := as.integer(!is.na(time_to_pressure))]
wr <- pp[lined_up_position %in% c("WR", "SLOT_WR") & !is.na(route_ran) & route_ran != ""]
wr[, slot := as.integer(lined_up_position == "SLOT_WR")]
for (r in c("GO", "HITCH", "CROSS", "IN", "POST", "OUT", "CORNER", "SLANT")) wr[, paste0("rt_", tolower(r)) := as.integer(route_ran == r)]
wr[, `:=`(sep = separation_at_pass_forward, in_motion = as.integer(in_motion_at_ball_snap), max_s_pre = max_s_pre_throw)]
ol <- pp[lined_up_position %in% c("T", "G", "C") & !is.na(peak_pressure_probability_allowed)]
ol[, `:=`(tackle_pos = as.integer(lined_up_position == "T"), center = as.integer(lined_up_position == "C"),
          ppp = peak_pressure_probability_allowed, dropback = dropback_duration,
          rushers = as.integer(pass_rushers_encountered), two_rushers = as.integer(pass_rushers_encountered >= 2))]
rts <- grep("^rt_", names(wr), value = TRUE)
sets <- list(
  "DL pressure ~ kinematics + situation" = mk(rush, "pressure", "binomial", c("edge"), c(plyr, "get_off", kin, situ)),
  "DL get-off ~ situation"               = mk(dl, "get_off", "gaussian", c("edge"), c(plyr, situ)),
  "WR separation ~ route + kinematics"   = mk(wr, "sep", "gaussian", c("slot"),
       c(plyr, rts, "cushion", "in_motion", "t_throw", "max_s_pre", setdiff(kin, "t_1yd"), situ)),
  "OL pressure prob allowed ~ pass set"  = mk(ol, "ppp", "gaussian", c("tackle_pos", "center"),
       c(plyr, "dropback", "rushers", kin, setdiff(situ, c("man", "cov0", "cov2", "cov4", "cov6")))))
saveRDS(sets, "output/playlevel_sets.rds")
if (nzchar(Sys.getenv("SKIP_SCREEN"))) quit(save = "no")

for (nm in names(sets)) with(sets[[nm]], {
  X <- as.matrix(d[, c(unpen, pen)]); ids <- unique(d$id); fold <- sample(rep_len(1:10, length(ids)))[match(d$id, ids)]
  g <- cv.glmnet(X, d$y, family = family, foldid = fold, penalty.factor = c(rep(0, length(unpen)), rep(1, length(pen))))
  dev <- function(s) 1 - g$cvm[g$lambda == g[[s]]] / g$cvm[1]
  b <- coef(g, s = "lambda.1se")[-1, 1]; b <- b[pen]; sel <- b[b != 0]; sel <- sel[order(-abs(sel))]
  ge <- geeglm(reformulate(c(unpen, pen), "y"), id = id, data = d, family = family, corstr = "independence")
  z <- summary(ge)$coefficients; z <- setNames(z$Estimate / z$Std.err, rownames(z))[pen]
  m <- table(d$id)
  cat(sprintf("\n== %s\n   %d players, %d plays (median %d, max %d per player); p = %d penalized; mean(y) = %.3f\n", nm,
              length(m), nrow(d), as.integer(median(m)), max(m), length(pen), if (family == "binomial") mean(d$y) else NA))
  cat(sprintf("   grouped-CV deviance explained vs unpenalized-only: %.3f (lambda.min), %.3f (lambda.1se)\n", dev("lambda.min"), dev("lambda.1se")))
  cat(sprintf("   LASSO keeps %d of %d at lambda.1se: %s\n", length(sel), length(pen), paste(sprintf("%s %+.3f", names(sel), sel), collapse = ", ")))
  zz <- z[order(-abs(z))]; cat(sprintf("   GEE robust |z| > 1.96: %d of %d. Top: %s\n", sum(abs(z) > 1.96), length(pen),
              paste(sprintf("%s %.1f", names(zz)[1:12], zz[1:12]), collapse = ", ")))
})

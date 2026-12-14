# data.R: raw Big Data Bowl files -> the two analysis data sets.
#
#   Step 1. Per player and play, movement measures from game tracking (speed at the snap,
#           distance covered in each half second, peak acceleration, time to throw, ...).
#           Saved to output/play_tracking_outcomes.csv. This step reads three years of
#           tracking data and is slow, so it is skipped if that file already exists.
#   Step 2. Filter and build the two analysis sets, each a list(d, family, unpen, pen):
#             pass_rush: defensive linemen who rushed the passer; outcome = pressure (0/1)
#             receivers: wide receivers who ran a route; outcome = separation (yards to the
#                        nearest defender when the ball is thrown)
#           Players need at least 50 plays. Covariates and the continuous outcome are
#           standardized (mean 0, SD 1); `d_raw` keeps the same rows in original units.
#           Saved to output/analysis_sets.rds.
#
# Needs the competition CSVs in nfl-big-data-bowl-2027/. Run from the repository root:
#   Rscript analysis/data.R
suppressMessages(library(data.table))
data_dir <- "nfl-big-data-bowl-2027"
dir.create("output", showWarnings = FALSE)

# --- Step 1: movement measures from tracking --------------------------------------------------
if (!file.exists("output/play_tracking_outcomes.csv")) {
  one_year <- function(yr) {
    t <- fread(file.path(data_dir, sprintf("game_tracking_%d.csv", yr)),
               select = c("game_id", "play_id", "nfl_id", "time", "x", "y", "s", "a", "event"))
    setorder(t, game_id, play_id, nfl_id, time)
    t[, f := seq_len(.N), by = .(game_id, play_id, nfl_id)]
    t[, snap := f[which(event == "ball_snap")[1]], by = .(game_id, play_id, nfl_id)]
    t[, pf := f[which(event == "pass_forward")[1]], by = .(game_id, play_id, nfl_id)]
    t <- t[!is.na(snap) & f >= snap]
    t[, k := f - snap]                                   # frames since snap (0.1 s each)
    t[, d := sqrt((x - x[1])^2 + (y - y[1])^2), by = .(game_id, play_id, nfl_id)]
    t[, .(n_post   = max(k),
          s0       = s[1],                               # speed at the snap
          d05      = d[k == 5][1], d10 = d[k == 10][1], d15 = d[k == 15][1], d20 = d[k == 20][1],
          s05      = s[k == 5][1], s10 = s[k == 10][1], s15 = s[k == 15][1],
          t_1yd    = (which(d >= 1)[1] - 1) / 10,        # seconds to move 1 yard
          max_a_1s = max(a[k <= 10]),
          max_s_2s = max(s[k <= 20]),
          max_s    = max(s),
          max_s_pre_throw = if (is.na(pf[1])) NA_real_ else max(s[f <= pf[1]]),
          t_throw  = (pf[1] - snap[1]) / 10,
          max_s_post_throw = if (is.na(pf[1])) NA_real_ else max(s[f > pf[1]], -Inf)),
      by = .(game_id, play_id, nfl_id)]
  }
  out <- rbindlist(lapply(2023:2025, one_year))
  out[is.infinite(max_s_post_throw), max_s_post_throw := NA]
  fwrite(out, "output/play_tracking_outcomes.csv")
  cat(nrow(out), "player-plays written to output/play_tracking_outcomes.csv\n")
}

# --- Step 2: plays, covariates and the two analysis sets --------------------------------------
games   <- fread(file.path(data_dir, "games.csv"))
combine <- fread(file.path(data_dir, "combine_results.csv"))
players <- fread(file.path(data_dir, "players.csv"))
pp <- fread(file.path(data_dir, "player_play.csv"))
pp <- merge(pp, games[season_type != "PRE", .(game_id, season, week, home_team_abbr)], by = "game_id")
pp <- pp[play_nullified_by_penalty == "N" & down %in% 1:4]
setorder(pp, nfl_id, game_id, play_id)
pp[, snap_no := seq_len(.N), by = .(nfl_id, game_id)]                 # player's nth snap of the game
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
  weight = combine_weight, height = combine_height,
  log_pick = log(fifelse(is.na(draft_overall_pick), 260L, draft_overall_pick)))]
pp[, red_zone := as.integer(yds_to_goal <= 20)]
pp[, `:=`(d05_10 = d10 - d05, d10_15 = d15 - d10)]

# Candidate covariate groups
player    <- c("weight", "height", "log_pick")
situation <- c("down2", "down3", "down4", "ytg", "long_ytg", "yds_to_goal", "red_zone", "qtr2", "qtr3", "qtr4",
               "two_min", "clock_left", "home", "score_diff", "win_prob", "ep", "snap_no", "week", "experience",
               "f_shotgun", "f_empty", "f_pistol", "f_iform", "r_3x1", "r_2x1", "r_3x2",
               "man", "cov0", "cov2", "cov4", "cov6")
movement  <- c("s0", "d05", "d05_10", "d10_15", "t_1yd", "max_a_1s")     # first 1.5 s after the snap

# One analysis set: complete cases, players with >= min_plays plays, standardized columns.
make_set <- function(d, y, family, unpen, pen, min_plays = 50) {
  d <- d[complete.cases(d[, c(y, unpen, pen), with = FALSE])]
  d <- d[, if (.N >= min_plays) .SD, by = nfl_id]
  setorder(d, nfl_id, game_id, play_id)
  raw <- d[, c("nfl_id", "game_id", "play_id", y, unpen, pen), with = FALSE]
  out <- copy(raw); setnames(out, y, "y")
  for (v in c(unpen, pen)) set(out, j = v, value = as.numeric(scale(as.numeric(out[[v]]))))
  if (family == "gaussian") out[, y := as.numeric(scale(y))] else out[, y := as.integer(y)]
  out[, id := as.integer(factor(nfl_id))]
  list(d = as.data.frame(out), d_raw = as.data.frame(raw), family = family, unpen = unpen, pen = pen)
}

# Pass rush: linemen who rushed the passer on a passing play. (`blitzing` marks "rushed".)
rush <- pp[lined_up_position %in% c("EDGE", "INTERIOR_LINE") & !is.na(player_get_off) & blitzing %in% TRUE &
           pass_result != ""]
rush[, `:=`(edge = as.integer(lined_up_position == "EDGE"), get_off = player_get_off,
            pressure = as.integer(!is.na(time_to_pressure)))]

# Receivers: wide receivers who ran a route.
wr <- pp[lined_up_position %in% c("WR", "SLOT_WR") & !is.na(route_ran) & route_ran != ""]
wr[, slot := as.integer(lined_up_position == "SLOT_WR")]
routes <- c("GO", "HITCH", "CROSS", "IN", "POST", "OUT", "CORNER", "SLANT")
for (r in routes) wr[, paste0("rt_", tolower(r)) := as.integer(route_ran == r)]
wr[, `:=`(sep = separation_at_pass_forward, in_motion = as.integer(in_motion_at_ball_snap),
          max_s_pre = max_s_pre_throw)]

sets <- list(
  pass_rush = make_set(rush, "pressure", "binomial", "edge",
                       c(player, "get_off", movement, situation)),
  receivers = make_set(wr, "sep", "gaussian", "slot",
                       c(player, paste0("rt_", tolower(routes)), "cushion", "in_motion", "t_throw", "max_s_pre",
                         setdiff(movement, "t_1yd"), situation)))
saveRDS(sets, "output/analysis_sets.rds")
for (nm in names(sets)) with(sets[[nm]], cat(sprintf("%s: %d players, %d plays, %d penalized covariates\n",
                                                   nm, length(unique(d$id)), nrow(d), length(pen))))
cat("Wrote output/analysis_sets.rds\n")

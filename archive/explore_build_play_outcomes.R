# Exploratory: per player-play outcomes computed from game tracking.
# Output: output/play_tracking_outcomes.csv (one row per game_id, play_id, nfl_id)
# Run from the repository root: Rscript analysis/explore_build_play_outcomes.R
suppressMessages(library(data.table))
data_dir <- "nfl-big-data-bowl-2027"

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
        s0       = s[1],                               # speed at the snap (motion / early jump)
        d05      = d[k == 5][1], d10 = d[k == 10][1], d15 = d[k == 15][1], d20 = d[k == 20][1],
        s05      = s[k == 5][1], s10 = s[k == 10][1], s15 = s[k == 15][1],
        t_1yd    = (which(d >= 1)[1] - 1) / 10,        # seconds to displace 1 yard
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
dir.create("output", showWarnings = FALSE)
fwrite(out, "output/play_tracking_outcomes.csv")
cat(nrow(out), "player-plays written\n"); print(summary(out[, .(n_post, s0, d10, s10, t_1yd, max_s, t_throw)]))

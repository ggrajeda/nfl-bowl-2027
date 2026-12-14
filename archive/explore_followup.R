# Exploratory follow-ups: (1) team vs player variance, (2) PGEE vs GEE on the best candidate.
suppressMessages({library(data.table); library(lme4); library(geepack); library(PGEE)})
source("analysis/explore_features.R"); set.seed(2027)
players <- fread(file.path(data_dir, "players.csv")); combine <- fread(file.path(data_dir, "combine_results.csv"))
games <- fread(file.path(data_dir, "games.csv")); pp <- fread(file.path(data_dir, "player_play.csv"))
pp <- merge(pp, games[season_type != "PRE", .(game_id, season)], by = "game_id")
pp <- merge(pp, fread("output/play_tracking_outcomes.csv"), by = c("game_id", "play_id", "nfl_id"))
pp <- merge(pp, combine[, .(nfl_id, combine_position, combine_weight, combine_height)], by = "nfl_id")
pp[, `:=`(late_down = as.integer(down >= 3), ytg = pmin(yards_to_go, 20), ts = paste(team_abbr, season),
          man = as.integer(team_coverage_man_zone == "MAN_COVERAGE"))]

vc <- function(lab, f, d) { v <- as.data.table(VarCorr(lmer(f, d)))[, .(grp, share = round(vcov / sum(vcov), 3))]
  cat(sprintf("%-32s %s\n", lab, paste(v$grp, v$share, collapse = "  "))) }
dl <- pp[combine_position == "DL" & lined_up_position %in% c("EDGE", "INTERIOR_LINE") & !is.na(player_get_off)]
dl[, edge := as.integer(lined_up_position == "EDGE")]
db <- pp[combine_position == "DB" & lined_up_position %in% c("CB", "SLOT_CB", "HIGH_SAFETY") & !is.na(cushion) & !is.na(coverage_assignment)]
cat("Variance shares (player, team-season, game, residual)\n")
# vc("DL max accel 1s", max_a_1s ~ edge + late_down + ytg + (1 | nfl_id) + (1 | ts) + (1 | game_id), dl)
# vc("DL speed at 1s", s10 ~ edge + late_down + ytg + (1 | nfl_id) + (1 | ts) + (1 | game_id), dl)
# vc("DB cushion", cushion ~ lined_up_position + late_down + ytg + (1 | nfl_id) + (1 | ts) + (1 | game_id), db)
cat("players per team-season, DL:", round(dl[, uniqueN(nfl_id), by = ts][, mean(V1)], 2), " DB:", round(db[, uniqueN(nfl_id), by = ts][, mean(V1)], 2), "\n")

# ---- PGEE vs GEE: WR max speed on routes; baseline weight/height/pick, all tracking features penalized
wr <- pp[combine_position == "WR" & lined_up_position %in% c("WR", "SLOT_WR") & !is.na(route_ran) & route_ran != "" & !is.na(man)]
wr[, `:=`(slot = as.integer(lined_up_position == "SLOT_WR"), go = as.integer(route_ran == "GO"),
          deep = as.integer(route_ran %in% c("POST", "CORNER")), short = as.integer(route_ran %in% c("HITCH", "FLAT", "SCREEN", "SLANT")))]
wr <- merge(wr, players[, .(nfl_id, draft_overall_pick)], by = "nfl_id")
wr[, log_pick := log(fifelse(is.na(draft_overall_pick), 260L, draft_overall_pick))]
F <- build_features("WR"); F <- F[, c("nfl_id", grep("^f40_|^go_right|^gauntlet", names(F), value = TRUE)), with = FALSE]  # reduced set: the full 83 made PGEE diverge
fv <- setdiff(names(F), "nfl_id")
for (v in fv) { z <- F[[v]]; z[is.na(z)] <- median(z, na.rm = TRUE); set(F, j = v, value = as.numeric(scale(z))) }
setnames(F, fv, make.names(fv)); fv <- make.names(fv)
wr <- merge(wr, F, by = "nfl_id"); wr <- wr[, if (.N >= 50) .SD, by = nfl_id]
wr <- wr[, .SD[sample(.N, min(.N, 60))], by = nfl_id]               # PGEE speed cap, as in pgee_vs_gee.R
un <- c("go", "deep", "short", "slot", "late_down", "ytg", "man", "combine_weight", "combine_height", "log_pick")
for (v in c("ytg", "combine_weight", "combine_height", "log_pick")) wr[, (v) := as.numeric(scale(get(v)))]
wr[, y := as.numeric(scale(max_s))]; wr[, id := as.integer(factor(nfl_id))]; setorder(wr, id, game_id, play_id)
d <- as.data.frame(wr[, c("y", "id", un, fv), with = FALSE])
cat(sprintf("\nWR max speed: %d players, %d routes, p = %d penalized\n", uniqueN(d$id), nrow(d), length(fv)))
form <- reformulate(c(un, fv), "y"); pindex <- seq_len(1 + length(un))
quiet <- function(e) { capture.output(v <- e); invisible(v) }
t0 <- Sys.time()
quiet(cv <- CVfit(form, id = id, data = d, family = gaussian(), scale.fix = FALSE, scale.value = 1, fold = 4,
                  lambda.vec = c(0.03, 0.06, 0.10, 0.15, 0.25, 0.40, 0.60), pindex = pindex, eps = 1e-6, maxiter = 30, tol = 1e-3))
cat(sprintf("CV lambda = %.2f (%.0f s)\n", cv$lam.opt, as.numeric(Sys.time() - t0, units = "secs")))
for (cs in c("independence", "exchangeable")) {
  quiet(pg <- PGEE(form, id = id, data = d, family = gaussian(), corstr = cs, scale.fix = FALSE, lambda = cv$lam.opt,
                   pindex = pindex, eps = 1e-6, maxiter = 30, tol = 1e-3))
  sp <- summary(pg)$coefficients; keep <- rownames(sp) %in% fv & abs(sp[, "Estimate"]) > 1e-3
  cat(sprintf("PGEE %s keeps %d of %d: %s\n", cs, sum(keep), length(fv),
              paste(sprintf("%s (%+.3f, z=%.1f)", rownames(sp)[keep], sp[keep, "Estimate"], sp[keep, "Robust z"]), collapse = "; ")))
  print(round(sp[un, c("Estimate", "Robust z")], 2))
}
ge <- geeglm(form, id = id, data = d, family = gaussian(), corstr = "exchangeable"); sg <- summary(ge)$coefficients
z <- sg[fv, "Estimate"] / sg[fv, "Std.err"]
cat(sprintf("Unpenalized GEE (exch): %d of %d penalized-set features with |z| > 1.96 (expected by chance: %.1f); max |coef| = %.2f\n",
            sum(abs(z) > 1.96, na.rm = TRUE), length(fv), 0.05 * length(fv), max(abs(sg[fv, "Estimate"]), na.rm = TRUE)))

# Exploratory: Combine tracking features, one row per player.
# Sourced by explore_screen.R; defines build_features(group) -> data.table keyed by nfl_id.
suppressMessages(library(data.table))
data_dir <- "nfl-big-data-bowl-2027"
.ct <- fread(file.path(data_dir, "combine_tracking.csv"))[entity_type == "PLAYER"]
setorder(.ct, event_id, time)
.ct[drill_name == "PASS_PRO-MIRROR_DRILL", drill_name := "PASS_PRO_MIRROR_DRILL"]
.ct[drill_name == "OVER_THE_SHOULDER_ADJUST", drill_name := "OVER_SHOULDER_ADJUST"]
.ct[drill_name == "SPEED_OUT_LEFT", drill_name := "SPEED_OUT_ROUTE_LEFT"]

forty_one <- function(x, y, s, a) {
  t  <- (seq_along(s) - 1) / 10
  d  <- sqrt((x - x[1])^2 + (y - y[1])^2)
  tt <- function(yd) if (max(d) >= yd) approx(d, t, yd, ties = "ordered")$y else NA_real_
  vmax <- max(s)
  tau <- tryCatch(coef(nls(s ~ v * (1 - exp(-t / tau)), start = list(v = vmax, tau = 1),
                           subset = t <= 5))[["tau"]], error = function(e) NA_real_)
  list(f40_t5 = tt(5), f40_t10 = tt(10), f40_t20 = tt(20), f40_t40 = tt(40),
       f40_fly20 = tt(40) - tt(20),
       f40_s_1s = s[11], f40_s_2s = s[21], f40_max_s = vmax, f40_max_a = max(a),
       f40_t_90pct = t[which(s >= 0.9 * vmax)[1]], f40_tau = tau)
}
drill_one <- function(s, a, dis) {
  ds <- diff(s) * 10
  list(dur = length(s) / 10, max_s = max(s), mean_s = mean(s), max_a = max(a),
       decel = if (length(ds)) -min(ds) else NA_real_, dist = sum(dis))
}
agg <- function(d, cols) d[, lapply(.SD, mean, na.rm = TRUE), by = nfl_id, .SDcols = cols]

build_features <- function(group, min_cover = 0.85) {
  ids <- fread(file.path(data_dir, "combine_results.csv"))[combine_position == group, nfl_id]
  f40 <- .ct[drill_type == "FORTY_YARD_DASH" & nfl_id %in% ids, forty_one(x, y, s, a), by = .(nfl_id, event_id)]
  f40 <- agg(f40, grep("^f40_", names(f40), value = TRUE))
  sk <- .ct[drill_type == paste0("SKILL_DRILLS_", group) & nfl_id %in% ids]
  keep <- sk[, .(cover = uniqueN(nfl_id) / length(ids)), by = drill_name][cover >= min_cover, drill_name]
  sk <- sk[drill_name %in% keep, drill_one(s, a, dis), by = .(nfl_id, event_id, drill_name)]
  sk <- sk[, lapply(.SD, mean, na.rm = TRUE), by = .(nfl_id, drill_name),
           .SDcols = c("dur", "max_s", "mean_s", "max_a", "decel", "dist")]
  short <- function(z) tolower(substr(gsub("_DRILL|_ROUTE|_AND|_TO|_DEGREE", "", z), 1, 22))
  sk[, drill := short(drill_name)]
  sk <- dcast(sk, nfl_id ~ drill, value.var = c("dur", "max_s", "mean_s", "max_a", "decel", "dist"))
  setnames(sk, names(sk)[-1], sub("^(dur|max_s|mean_s|max_a|decel|dist)_(.*)$", "\\2.\\1", names(sk)[-1]))
  merge(f40, sk, by = "nfl_id")
}

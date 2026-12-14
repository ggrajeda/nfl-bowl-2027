# figures.R: every figure in the slides and report. Run from the repository root:
#   Rscript analysis/figures.R
# Each figure is skipped (with a message) if the results it needs do not exist yet:
#   figures/separation_stability.pdf, figures/separation_coefs.pdf  <- output/receivers_results.csv (run.R)
#   figures/sim_talent.pdf                                          <- output/sim_talent_summary.csv (sim_talent.R)
suppressMessages(library(ggplot2))
dir.create("figures", showWarnings = FALSE)

# --- Receivers: which covariates GEE, LASSO and PGEE keep, and PGEE stability -----------------
#   GEE: |z| > 1.96 (exchangeable); LASSO: kept at lambda.1se; PGEE: kept at the one-SE lambda
#   (exchangeable); stability: share of 50 half-samples of players in which PGEE keeps it.
if (!file.exists("output/receivers_results.csv")) {
  cat("Skipping receiver figures: run Rscript analysis/run.R receivers first
")
} else {
  r <- read.csv("output/receivers_results.csv")
  r$gee   <- abs(r$gee_z_exc) > 1.96
  r$lasso <- r$lasso_1se != 0
  r$pgee  <- r$pgee_1se_exc != 0
  r <- r[r$gee | r$lasso | r$pgee, ]
  
  labels <- c(
    weight = "Weight", height = "Height", log_pick = "Draft position",
    rt_go = "Route: go", rt_hitch = "Route: hitch", rt_cross = "Route: cross", rt_in = "Route: in",
    rt_post = "Route: post", rt_out = "Route: out", rt_corner = "Route: corner", rt_slant = "Route: slant",
    cushion = "Defender's start distance", in_motion = "Already moving", t_throw = "Time to throw",
    max_s_pre = "Peak speed before throw", s0 = "Speed at the snap", d05 = "Distance, 0-0.5 s",
    d05_10 = "Distance, 0.5-1.0 s", d10_15 = "Distance, 1.0-1.5 s", max_a_1s = "Peak acceleration",
    down2 = "Second down", down3 = "Third down", down4 = "Fourth down", ytg = "Yards to go",
    long_ytg = "8+ yards to go", yds_to_goal = "Yards to end zone", red_zone = "Red zone",
    qtr2 = "Quarter 2", qtr3 = "Quarter 3", qtr4 = "Quarter 4", two_min = "Final two minutes",
    clock_left = "Time left in quarter", home = "Home team", score_diff = "Score difference",
    win_prob = "Win probability", ep = "Expected points", snap_no = "Plays so far in game",
    week = "Week", experience = "Years in league", f_shotgun = "Shotgun", f_empty = "Empty backfield",
    f_pistol = "Pistol", f_iform = "I-formation", r_3x1 = "3x1 receivers", r_2x1 = "2x1 receivers",
    r_3x2 = "3x2 receivers", man = "Man coverage", cov0 = "Cover 0", cov2 = "Cover 2 zone",
    cov4 = "Cover 4 zone", cov6 = "Cover 6 zone")
  r$label <- ifelse(r$term %in% names(labels), labels[r$term], r$term)
  # Order: PGEE-kept covariates first (most stable at the top), then the rest by stability.
  r <- r[order(r$pgee, r$stab_exc), ]
  r$label <- factor(r$label, levels = r$label)
  
  cols <- c(GEE = "grey45", LASSO = "#E0882B", PGEE = "#5B3FA0")
  heads <- c(GEE = sprintf("GEE\n(%d)", sum(r$gee)), LASSO = sprintf("LASSO\n(%d)", sum(r$lasso)),
             PGEE = sprintf("PGEE\n(%d)", sum(r$pgee)), stab = "PGEE\nstability")
  tiles <- rbind(data.frame(label = r$label, col = unname(heads["GEE"]),   kept = r$gee,   fill = unname(cols["GEE"])),
                 data.frame(label = r$label, col = unname(heads["LASSO"]), kept = r$lasso, fill = unname(cols["LASSO"])),
                 data.frame(label = r$label, col = unname(heads["PGEE"]),  kept = r$pgee,  fill = unname(cols["PGEE"])))
  tiles$fill[!tiles$kept] <- "white"
  stab <- data.frame(label = r$label, col = unname(heads["stab"]), value = r$stab_exc)
  level_cols <- unname(heads)
  
  p <- ggplot() +
    geom_tile(data = tiles, aes(factor(col, levels = level_cols), label, fill = fill),
              colour = "grey80", width = 0.9, height = 0.85) +
    geom_tile(data = stab, aes(factor(col, levels = level_cols), label, alpha = value),
              fill = cols["PGEE"], colour = "grey80", width = 0.9, height = 0.85) +
    geom_text(data = stab, aes(factor(col, levels = level_cols), label,
                               label = sprintf("%.0f%%", 100 * value),
                               colour = ifelse(value >= 0.5, "white", "grey25")), size = 2.6) +
    scale_fill_identity() + scale_colour_identity() +
    scale_alpha_continuous(range = c(0.05, 1), limits = c(0, 1), guide = "none") +
    scale_x_discrete(position = "top", drop = FALSE) +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(panel.grid = element_blank(), axis.text.x.top = element_text(face = "bold"))
  
  ggsave("figures/separation_stability.pdf", p, width = 5.2, height = 6.2, device = "pdf")
  cat("Wrote figures/separation_stability.pdf:", nrow(r), "covariates kept by at least one method\n")

  r <- read.csv("output/receivers_results.csv")
  r <- r[r$stab_exc >= 0.8, ]                     # stable set: kept in >= 80% of half-samples
  
  labels <- c(rt_go = "Route: go", rt_hitch = "Route: hitch", rt_in = "Route: in", rt_post = "Route: post",
              rt_out = "Route: out", rt_corner = "Route: corner", rt_cross = "Route: cross", rt_slant = "Route: slant",
              cushion = "Defender's start distance", man = "Man coverage", cov2 = "Cover 2 zone",
              cov0 = "Cover 0", red_zone = "Red zone", s0 = "Moving at the snap", ytg = "Yards to go")
  r$label <- ifelse(r$term %in% names(labels), labels[r$term], r$term)
  r$label <- factor(r$label, levels = r$label[order(r$pgee_1se_exc)])
  
  long <- rbind(data.frame(label = r$label, method = "GEE",   est = r$gee_exc),
                data.frame(label = r$label, method = "LASSO", est = r$lasso_1se),
                data.frame(label = r$label, method = "PGEE",  est = r$pgee_1se_exc))
  long$method <- factor(long$method, levels = c("PGEE", "GEE", "LASSO"))
  
  p <- ggplot(long, aes(est, label, colour = method, shape = method)) +
    geom_vline(xintercept = 0, colour = "grey70") +
    geom_point(size = 2.6, stroke = 1) +
    scale_colour_manual(values = c(PGEE = "#5B3FA0", GEE = "grey55", LASSO = "#E0882B")) +
    scale_shape_manual(values = c(PGEE = 16, GEE = 1, LASSO = 4)) +
    labs(x = "Effect on separation (SD per SD of covariate)", y = NULL, colour = NULL, shape = NULL) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "top", panel.grid.minor = element_blank(), panel.grid.major.y = element_blank())
  
  ggsave("figures/separation_coefs.pdf", p, width = 5.5, height = 5, device = "pdf")
  cat("Wrote figures/separation_coefs.pdf\n")
}

# --- Latent-talent simulation: regular vs weighted PGEE (one-SE rule) ------------------------
#   Left: how often x4 is selected. Right: mean estimate of x4 (truth 0), +/- 1 SD.
if (!file.exists("output/sim_talent_summary.csv")) {
  cat("Skipping sim_talent.pdf: run Rscript analysis/sim_talent.R collect first
")
} else {
  s <- read.csv("output/sim_talent_summary.csv")
  s <- s[s$fit == "pgee_1se" & s$method %in% c("independence", "cluster_weighted"), ]
  s$Method   <- factor(ifelse(s$method == "independence", "PGEE", "Weighted PGEE"),
                       levels = c("PGEE", "Weighted PGEE"))
  # Scenario labels: None = control; Weak / Strong / Very strong = kappa 2 / 10 / 50
  s$Scenario <- factor(c("non-informative" = "None", "kappa = 2" = "Weak", "kappa = 10" = "Strong",
                         "kappa = 50" = "Very strong")[s$scenario],
                       levels = c("None", "Weak", "Strong", "Very strong"))
  
  long <- rbind(
    data.frame(Scenario = s$Scenario, Method = s$Method, panel = "x4 wrongly selected (%)",
               value = 100 * s$x4_selected, lo = NA, hi = NA),
    data.frame(Scenario = s$Scenario, Method = s$Method, panel = "x4 estimate (truth 0)",
               value = s$x4_mean, lo = s$x4_mean - s$x4_sd, hi = s$x4_mean + s$x4_sd))
  long$panel <- factor(long$panel, levels = c("x4 wrongly selected (%)", "x4 estimate (truth 0)"))
  truth <- data.frame(panel = factor("x4 estimate (truth 0)", levels = levels(long$panel)), y = 0)
  
  dodge <- position_dodge(width = 0.35)
  p <- ggplot(long, aes(Scenario, value, colour = Method, group = Method)) +
    geom_hline(data = truth, aes(yintercept = y), colour = "grey60", linetype = "dashed") +
    geom_line(position = dodge, linewidth = 0.8) +
    geom_errorbar(aes(ymin = lo, ymax = hi), position = dodge, width = 0.15, na.rm = TRUE) +
    geom_point(position = dodge, size = 2.8) +
    facet_wrap(~ panel, scales = "free_y") +
    scale_colour_manual(values = c("PGEE" = "#5B3FA0", "Weighted PGEE" = "#188038")) +
    labs(x = "How strongly playing time follows talent", y = NULL, colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "top", panel.grid.minor = element_blank(),
          panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", size = 12))
  
  ggsave("figures/sim_talent.pdf", p, width = 8, height = 4, device = "pdf")
  cat("Wrote figures/sim_talent.pdf\n")
}

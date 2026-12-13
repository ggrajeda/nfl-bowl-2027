# Collect the latent-talent simulation: read output/sim_talent/task_*.rds, compute the true
# values, and summarize each scenario and method.
# Usage (from the repository root): Rscript analysis/sim_talent_collect.R
# Writes output/sim_talent_summary.csv and output/sim_talent_truth.csv.
source("analysis/sim_talent_functions.R")

# --- Read the task files; report missing tasks -----------------------------------------------
n_tasks <- nrow(SCENARIOS) * REPS
files   <- sprintf("output/sim_talent/task_%03d.rds", seq_len(n_tasks))
missing <- which(!file.exists(files))
if (length(missing) > 0) {
  runs <- split(missing, cumsum(c(1, diff(missing) != 1)))
  spec <- paste(sapply(runs, function(r) if (length(r) == 1) r else paste0(r[1], "-", r[length(r)])), collapse = ",")
  cat(length(missing), "tasks missing. Rerun them with:\n  sbatch --array=", spec, " slurm/sim_talent.sbatch\n\n", sep = "")
}
results <- lapply(files[file.exists(files)], readRDS)
if (length(results) == 0) stop("no task files found in output/sim_talent/")

# --- True values (exact; see sim_talent_functions.R) ------------------------------------------
set.seed(1)
truth <- lapply(SCENARIOS$kappa, true_values)
names(truth) <- SCENARIOS$name
truth_table <- do.call(rbind, lapply(names(truth), function(s)
  data.frame(scenario = s, target = rownames(truth[[s]]), truth[[s]], check.names = FALSE)))
write.csv(truth_table, "output/sim_talent_truth.csv", row.names = FALSE)

# --- Summaries --------------------------------------------------------------------------------
# For each scenario and method (independence / exchangeable / cluster_weighted, each as GEE,
# PGEE at the CV minimum and PGEE at the 1-SE lambda):
#   x1_*, x4_*: mean estimate, bias against the player-average truth, SD across
#     replications, coverage of the 95% interval (GEE only; PGEE intervals for dropped
#     coefficients do not exist), and how often the covariate is selected.
#     x1 matters for everyone and more for talented players; x4 matters only through talent.
#   TP: average number of the 3 ACTIVE covariates selected.
#   FP: average number of the other penalized covariates selected (TALENT_ONLY excluded).
#   converged: share of fits that converged.
summarize <- function(res, scen) {
  tv  <- truth[[scen]]["player_average", ]
  pen <- COVS
  noise <- setdiff(pen, c(ACTIVE, TALENT_ONLY))
  keys <- names(res[[1]]$estimates)
  do.call(rbind, lapply(keys, function(k) {
    est <- sapply(res, function(r) r$estimates[[k]])
    se  <- sapply(res, function(r) r$se[[k]])
    sel <- sapply(res, function(r) r$selected[[k]])
    row <- data.frame(scenario = scen, method = sub("\\..*", "", k), fit = sub(".*\\.", "", k),
                      reps = length(res),
                      cor_talent_size = mean(sapply(res, `[[`, "cor_talent_size")))
    for (v in TRACKED) {
      row[[paste0(v, "_mean")]]  <- mean(est[v, ])
      row[[paste0(v, "_bias")]]  <- mean(est[v, ]) - tv[v]
      row[[paste0(v, "_sd")]]    <- sd(est[v, ])
      row[[paste0(v, "_cover")]] <- if (grepl("^gee", sub(".*\\.", "", k)))
        mean(abs(est[v, ] - tv[v]) <= 1.96 * se[v, ], na.rm = TRUE) else NA
      row[[paste0(v, "_selected")]] <- mean(sel[v, ])
    }
    row$TP <- mean(colSums(sel[ACTIVE, , drop = FALSE]))
    row$FP <- mean(colSums(sel[noise, , drop = FALSE]))
    row$converged <- mean(sapply(res, function(r) r$converged[[k]]))
    row
  }))
}

by_scenario <- split(results, sapply(results, `[[`, "scenario"))
summary_table <- do.call(rbind, lapply(SCENARIOS$name[SCENARIOS$name %in% names(by_scenario)],
                                       function(s) summarize(by_scenario[[s]], s)))
rownames(summary_table) <- NULL
write.csv(summary_table, "output/sim_talent_summary.csv", row.names = FALSE)

cat("True values (player-average = target of cluster-weighted GEE; play-average = target of\n",
    "ordinary independence GEE):\n", sep = "")
print(truth_table[, c("scenario", "target", "(Intercept)", union(TRACKED, ACTIVE))], digits = 3)
cat("\nSummary (bias against the player-average truth):\n")
print(summary_table, digits = 3)
cat("\nWrote output/sim_talent_summary.csv and output/sim_talent_truth.csv\n")

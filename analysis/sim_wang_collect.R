# Combine the finished Example 1 tasks (output/sim_wang/task_*.rds) into the paper's Tables 1 and 2.
# Usage (from the repository root): Rscript analysis/sim_wang_collect.R
# Writes output/sim_wang_table1.csv and output/sim_wang_table2.csv and prints both tables.
source("analysis/sim_wang_functions.R")

files <- list.files("output/sim_wang", pattern = "^task_\\d+\\.rds$", full.names = TRUE)
if (length(files) == 0) stop("no finished tasks in output/sim_wang/")
results <- lapply(files, readRDS)

done    <- sapply(results, `[[`, "task")
missing <- setdiff(seq_len(length(RHOS) * REPS), done)
cat(length(done), "of", length(RHOS) * REPS, "tasks finished\n")
# Write the missing tasks as ranges (e.g. "2-100,102-200"), the format sbatch --array accepts.
as_ranges <- function(x) {
  runs <- split(x, cumsum(c(1, diff(x) != 1)))
  paste(sapply(runs, function(r) if (length(r) == 1) r else paste0(r[1], "-", r[length(r)])), collapse = ",")
}
if (length(missing)) cat("Missing tasks; resubmit with: sbatch --array=", as_ranges(missing), " slurm/sim_wang.sbatch\n", sep = "")

table1_all <- list(); table2_all <- list()
for (rho in RHOS) {
  reps <- results[sapply(results, `[[`, "rho") == rho]
  if (length(reps) == 0) next
  t1 <- make_table1(reps); t2 <- make_table2(reps)
  cat(sprintf("\n===== rho = %.1f (%d replications) =====\n", rho, length(reps)))
  cat("\nTable 1: MSE, under (U) / over (O) / exact selection, true and false positives\n")
  print(t1)
  cat("\nTable 2 (PGEE): |bias|, sandwich SD (SD1), empirical SD (SD2), 95% coverage (CP, %)\n")
  print(t2, digits = 3)
  table1_all[[length(table1_all) + 1]] <- data.frame(rho = rho, method = rownames(t1), t1, row.names = NULL)
  table2_all[[length(table2_all) + 1]] <- data.frame(rho = rho, t2)
}
write.csv(do.call(rbind, table1_all), "output/sim_wang_table1.csv", row.names = FALSE)
write.csv(do.call(rbind, table2_all), "output/sim_wang_table2.csv", row.names = FALSE)
cat("\nWrote output/sim_wang_table1.csv and output/sim_wang_table2.csv\n")

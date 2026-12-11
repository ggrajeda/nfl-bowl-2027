# One task of the Example 1 simulation: one replication for one value of rho.
# Task t = 1, ..., length(RHOS) * REPS (200 by default):
#   tasks   1-100 -> rho = 0.5, replications 1-100
#   tasks 101-200 -> rho = 0.8, replications 1-100
# Usage (from the repository root): Rscript analysis/sim_wang_task.R <task>
# On the cluster the task number comes from the SLURM job array (slurm/sim_wang.sbatch).
# Writes output/sim_wang/task_<t>.rds.
source("analysis/sim_wang_functions.R")

task <- as.integer(commandArgs(trailingOnly = TRUE)[1])
if (is.na(task) || task < 1 || task > length(RHOS) * REPS) stop("task must be between 1 and ", length(RHOS) * REPS)
rho <- RHOS[(task - 1) %/% REPS + 1]
rep <- (task - 1) %% REPS + 1

set.seed(2012 * 1000 + task)                 # a different, reproducible seed for every task
start  <- Sys.time()
result <- one_replication(rho)
result$rho <- rho; result$rep <- rep; result$task <- task

dir.create("output/sim_wang", recursive = TRUE, showWarnings = FALSE)
saveRDS(result, sprintf("output/sim_wang/task_%03d.rds", task))
cat(sprintf("task %d: rho = %.1f, replication %d done in %.1f minutes\n",
            task, rho, rep, as.numeric(Sys.time() - start, units = "mins")))

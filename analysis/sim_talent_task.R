# One task of the latent-talent simulation: one replication for one scenario.
# Task t = 1, ..., nrow(SCENARIOS) * REPS (400 by default):
#   tasks   1-100 -> non-informative,  101-200 -> kappa = 2,
#   tasks 201-300 -> kappa = 10,       301-400 -> kappa = 50.
# Usage (from the repository root): Rscript analysis/sim_talent_task.R <task>
# On the cluster the task number comes from the SLURM job array (slurm/sim_talent.sbatch).
# Writes output/sim_talent/task_<t>.rds.
source("analysis/sim_talent_functions.R")

task <- as.integer(commandArgs(trailingOnly = TRUE)[1])
if (is.na(task) || task < 1 || task > nrow(SCENARIOS) * REPS)
  stop("task must be between 1 and ", nrow(SCENARIOS) * REPS)
scenario <- (task - 1) %/% REPS + 1
rep      <- (task - 1) %% REPS + 1

set.seed(2027 * 1000 + task)                 # a different, reproducible seed for every task
start  <- Sys.time()
result <- one_talent_replication(SCENARIOS$kappa[scenario])
result$scenario <- SCENARIOS$name[scenario]; result$rep <- rep; result$task <- task

dir.create("output/sim_talent", recursive = TRUE, showWarnings = FALSE)
saveRDS(result, sprintf("output/sim_talent/task_%03d.rds", task))
cat(sprintf("task %d: %s, replication %d done in %.1f minutes\n",
            task, SCENARIOS$name[scenario], rep, as.numeric(Sys.time() - start, units = "mins")))

#!/bin/bash
# SLURM job array for the latent-talent (informative cluster size) simulation.
# 400 tasks = 4 scenarios x 100 replications; each task takes roughly 5 minutes on one core.
#
# Needs output/playlevel_sets.rds on the cluster (it is not in git). From your laptop:
#   scp output/playlevel_sets.rds <user>@login.rc.fas.harvard.edu:<path>/nfl-bowl-2027/output/
#
# Submit from the repository root:
#   mkdir -p logs
#   sbatch slurm/sim_talent.sbatch
# Then, when all tasks are done:
#   module load R
#   Rscript analysis/sim_talent_collect.R
#SBATCH --job-name=talent
#SBATCH --array=1-400
#SBATCH --partition=shared
#SBATCH --time=01:00:00
#SBATCH --mem=1G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/talent_%A_%a.out

module load R

# one thread per task, so the tasks do not compete for cores
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
Rscript analysis/sim_talent_task.R "$SLURM_ARRAY_TASK_ID"

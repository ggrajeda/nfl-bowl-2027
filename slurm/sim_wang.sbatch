#!/bin/bash
# SLURM job array for the Wang, Zhou and Qu (2012) Example 1 simulation.
# 200 tasks = 2 values of rho x 100 replications; each task takes ~1-2 minutes on one core.
#
# Submit from the repository root:
#   mkdir -p logs
#   sbatch slurm/sim_wang.sbatch
# Then, when all tasks are done:
#   Rscript analysis/sim_wang_collect.R
#
# Check the partition name and R module for your cluster (`sinfo` lists partitions,
# `module avail R` lists R versions).
#SBATCH --job-name=wang_ex1
#SBATCH --array=1-200
#SBATCH --partition=shared
#SBATCH --time=00:30:00
#SBATCH --mem=2G
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/wang_ex1_%A_%a.out

module load R

# one thread per task, so 200 tasks do not compete for cores
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

cd "$SLURM_SUBMIT_DIR"
Rscript analysis/sim_wang_task.R "$SLURM_ARRAY_TASK_ID"

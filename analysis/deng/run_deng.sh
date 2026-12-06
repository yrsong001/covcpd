#!/bin/bash
# Runs 03_deng_covcpd.R for the 29 pathways as a Slurm array, one pathway per task (ids 1-30 without 28, see
# 02_deng_pathways.R). Submit from analysis/deng after `mkdir -p logs`; then run `Rscript 04_deng_figures.R`.
# Without Slurm: for id in $(cut -f1 inputs/deng_pathways.tsv | tail -n +2); do Rscript 03_deng_covcpd.R $id 8; done
#SBATCH --job-name=deng_covcpd
#SBATCH --array=1-27,29,30
#SBATCH --cpus-per-task=8
#SBATCH --mem=8G
#SBATCH --time=2:00:00
#SBATCH --output=logs/deng_%a.log
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
Rscript 03_deng_covcpd.R "$SLURM_ARRAY_TASK_ID" "$SLURM_CPUS_PER_TASK"

#!/bin/bash
#SBATCH --job-name=example
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=24:00:00          # Leo5 default is 24 h, maximum 10 days
#SBATCH --output=logs/%x_%j.out  # logs/ is created by setup/link_data.sh
# #SBATCH --mail-type=END,FAIL
# #SBATCH --mail-user=you@uibk.ac.at

# Submit from the repo root:   sbatch slurm/example_job.slurm
set -euo pipefail

cd "$SLURM_SUBMIT_DIR"
source config/paths.sh           # -> $PROJECT_DATA, $PROJECT_RESULTS on $SCRATCH

# --- software ---
# Either environment modules:
#   module load <tool>/<version>          # `module avail` lists what exists
# or your own conda/micromamba env:
#   eval "$(micromamba shell hook -s bash)"; micromamba activate r-tools

echo "[$(date)] $SLURM_JOB_NAME ($SLURM_JOB_ID) on $(hostname), ${SLURM_CPUS_PER_TASK} CPUs"

# --- work ---
Rscript scripts/R/00_example.R

echo "[$(date)] done"

#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# config/paths.sh  —  machine-aware paths for bash scripts and SLURM jobs
#
# Usage (from any script in the repo):
#   source "$(git rev-parse --show-toplevel)/config/paths.sh"
# In SLURM jobs (the job script is copied to a spool dir, so use the submit dir):
#   source "${SLURM_SUBMIT_DIR}/config/paths.sh"
#
# Exports: MACHINE, DATA_ROOT, PROJECT_DATA, PROJECT_RESULTS
# Override detection by setting PROJECT_MACHINE=linux|mac|leo5 in ~/.bashrc.
# -----------------------------------------------------------------------------

# Name of this project's folder on the shared drive / on $SCRATCH.
# Change this once per project.
PROJECT_NAME="PolyploidLuzula"

detect_machine() {
  if [[ -n "${PROJECT_MACHINE:-}" ]]; then
    echo "$PROJECT_MACHINE"
  elif [[ "$(uname -s)" == "Darwin" ]]; then
    echo "mac"
  elif [[ -d "/mnt/zidshare" ]]; then
    echo "linux"
  else
    echo "leo5"
  fi
}

MACHINE="$(detect_machine)"

# shellcheck disable=SC1073
case "$MACHINE" in
  linux)
    DATA_ROOT="/mnt/zidshare/FG_Biodiversität/Valentin/Projects"
    ;;
  mac)
    # Mounted via Finder: smb://zidshare/Botanik/AG_Botanik
    # If mounted twice, macOS may name it AG_Botanik-1 — unmount the duplicate.
    DATA_ROOT="/Volumes/AG_Botanik/FG_Biodiversität/Valentin/Projects" ;;
    # shellcheck disable=SC1072
    ;;
  leo5)
    # The share is not mounted on the cluster: stage data to $SCRATCH (see README).
    DATA_ROOT="${SCRATCH:?SCRATCH is not set}/Projects"
    ;;
  *)
    echo "paths.sh: unknown machine '$MACHINE'" >&2
    return 1 2>/dev/null || exit 1
    ;;
esac

PROJECT_DATA="${DATA_ROOT}/${PROJECT_NAME}/data"
PROJECT_RESULTS="${DATA_ROOT}/${PROJECT_NAME}/results"

if [[ ! -d "$DATA_ROOT" ]]; then
  echo "paths.sh: WARNING — DATA_ROOT not found: $DATA_ROOT (drive not mounted?)" >&2
fi

export MACHINE PROJECT_NAME DATA_ROOT PROJECT_DATA PROJECT_RESULTS

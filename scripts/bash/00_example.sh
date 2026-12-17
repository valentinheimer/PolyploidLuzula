#!/usr/bin/env bash
# Example bash script using the shared path config.
set -euo pipefail
source "$(git rev-parse --show-toplevel)/config/paths.sh"

echo "Machine:  $MACHINE"
echo "Data:     $PROJECT_DATA"
echo "Results:  $PROJECT_RESULTS"

# Always quote paths: the drive path contains a non-ASCII character (ä).
# ls "$PROJECT_DATA"

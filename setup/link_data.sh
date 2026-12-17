#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# One-time per clone: create data/ and results/ symlinks pointing to the right
# place on this machine (network drive on Linux/Mac, $SCRATCH on Leo5).
#   bash setup/link_data.sh
# -----------------------------------------------------------------------------
set -euo pipefail

REPO="$(git rev-parse --show-toplevel)"
cd "$REPO"
source config/paths.sh

mkdir -p "$PROJECT_DATA" "$PROJECT_RESULTS" logs

for name in data results; do
  target_var="PROJECT_${name^^}"
  target="${!target_var}"
  if [[ -e "$name" && ! -L "$name" ]]; then
    echo "  $name/ exists and is not a symlink — leaving it alone" >&2
    continue
  fi
  ln -sfn "$target" "$name"
  echo "  $name -> $target"
done

echo "Done ($MACHINE)."

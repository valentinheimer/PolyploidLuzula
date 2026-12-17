#!/usr/bin/env bash
# =============================================================================
# select_samples.sh
# Select N random samples per species, preferring one sample per population.
# If there are fewer populations than N, remaining slots are filled randomly
# from all samples of that species (without replacement where possible).
#
# Usage: bash select_samples.sh <input_file> [n_samples] [seed]
#   input_file : tab-separated file with header: Species  Sample  Pop
#   n_samples  : number of samples to select per species (default: 83)
#   seed       : random seed for reproducibility (default: 42)
#
# Output: tab-separated to stdout (Species  Sample  Pop)
# Requires: python3 (standard on all modern systems)
# =============================================================================

set -euo pipefail

INPUT="${1:-}"
N="${2:-83}"
SEED="${3:-42}"

if [[ -z "$INPUT" ]]; then
    echo "Usage: $0 <input_file> [n_samples] [seed]" >&2
    exit 1
fi

if [[ ! -f "$INPUT" ]]; then
    echo "Error: file '$INPUT' not found." >&2
    exit 1
fi

python3 - "$INPUT" "$N" "$SEED" << 'PYEOF'
import sys
import random
from collections import defaultdict, OrderedDict

input_file = sys.argv[1]
n          = int(sys.argv[2])
seed       = int(sys.argv[3])

rng = random.Random(seed)

# Read data
species_samples = defaultdict(list)        # species -> [(sample, pop), ...]
species_pop_rep = defaultdict(OrderedDict) # species -> {pop: first_sample}

with open(input_file) as fh:
    header = fh.readline()  # skip header
    for line in fh:
        line = line.rstrip("\n")
        if not line:
            continue
        parts = line.split("\t")
        species, sample, pop = parts[0], parts[1], parts[2]
        species_samples[species].append((sample, pop))
        if pop not in species_pop_rep[species]:
            species_pop_rep[species][pop] = (sample, pop)

print("Species\tSample\tPop")

for sp in sorted(species_samples.keys()):
    all_samples = species_samples[sp]
    pop_reps    = list(species_pop_rep[sp].values())  # one per population

    # Step 1: shuffle pop representatives and pick up to n
    rng.shuffle(pop_reps)
    chosen     = pop_reps[:n]
    chosen_set = set(chosen)

    # Step 2: fill remaining slots from unchosen samples
    if len(chosen) < n:
        pool = [s for s in all_samples if s not in chosen_set]
        rng.shuffle(pool)
        needed = n - len(chosen)
        if len(pool) >= needed:
            chosen += pool[:needed]
        else:
            chosen += pool
            print(
                f"WARNING: species {sp} has only {len(chosen)} unique samples "
                f"(requested {n})",
                file=sys.stderr
            )

    for sample, pop in chosen:
        print(f"{sp}\t{sample}\t{pop}")
PYEOF

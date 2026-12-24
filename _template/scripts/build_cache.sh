#!/usr/bin/env bash
# Populate C<NN>_CACHE from primary public sources for clean-checkout replay.
# Replace <NN> with the conjecture number and document exact accessions in METHODS.md.
set -euo pipefail

CACHE_ROOT="${C<NN>_CACHE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/cache}"
mkdir -p "${CACHE_ROOT}"

echo "Populating cache at: ${CACHE_ROOT}"
# Example:
# curl -fsSL "https://files.rcsb.org/download/1QBJ.pdb" -o "${CACHE_ROOT}/1QBJ.pdb"
echo "Done. (Replace stub commands with pinned downloads for this conjecture.)"

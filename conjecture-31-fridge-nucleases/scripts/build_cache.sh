#!/usr/bin/env bash
# Populate C31_CACHE from primary public sources for clean-checkout replay of Conjecture #31 (FRIDGE).
# Output filenames match the exact paths read by scripts/audit_p1..p4_*.py.
set -euo pipefail

CACHE_ROOT="${C31_CACHE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/cache}"
mkdir -p "${CACHE_ROOT}/raw_inputs" \
         "${CACHE_ROOT}/p1_family_structure" \
         "${CACHE_ROOT}/p2_repeats_guides" \
         "${CACHE_ROOT}/p3_depletion_evolution" \
         "${CACHE_ROOT}/p4_rnaseq_wetlab"

echo "Populating C31_CACHE at: ${CACHE_ROOT}"

# 1. Conjecture #31 live JSON, published gel panel, and Yoon et al. (2026) technical paper
curl -fsSL "https://conjectures.claude.com/data/c/31/v2/page.json" \
  -o "${CACHE_ROOT}/raw_inputs/c31_page.json"
curl -fsSL "https://conjectures.claude.com/data/c/31/v2/files/6d111be2c40ce387d3bdc9612621976eed3b06c762fecca50b063a0062a05f41-482336/figures/paper-2de.png" \
  -o "${CACHE_ROOT}/raw_inputs/paper-2de.png"
curl -fsSL -L "https://www.anthropic.com/document/scaling-agentic-discovery-reveals-anomalous-biological-phenomena" \
  -o "${CACHE_ROOT}/raw_inputs/yoon_2026.pdf"

# 2. Reference structures (RCSB PDB + AlphaFold DB v2 archived model for QIG57856.1 / A0A6G6XIK6)
for pdb in 9MTY 8WT6; do
  curl -fsSL "https://files.rcsb.org/download/${pdb}.cif" \
    -o "${CACHE_ROOT}/p1_family_structure/${pdb}.cif"
done
curl -fsSL --compressed "https://alphafold.ebi.ac.uk/files/AF-0000000000271511-model_v2.pdb" \
  -o "${CACHE_ROOT}/p1_family_structure/AF_A0A6G6XIK6.pdb"

# 3. Core Microbacterium Cluster GD phage genomes (GenBank format with parts for P2/P3)
for acc in MN908685.1 MZ150783.1 PZ531200.1 ON637770.1 OK040793.1 OP068343.1 OK040790.1 NC_073468.1; do
  curl -fsSL "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=gbwithparts&retmode=text" \
    -o "${CACHE_ROOT}/p2_repeats_guides/${acc}.gb"
  sleep 0.45
done

# 4. ENA circular Chloroflexota MAG chromosomes (.fna read by Pillar 1)
for acc in OZ512466.1 OZ516070.1 OZ524933.1; do
  curl -fsSL "https://www.ebi.ac.uk/ena/browser/api/fasta/${acc}" \
    -o "${CACHE_ROOT}/p1_family_structure/${acc}.fna"
  sleep 0.45
done

echo "Core pinned inputs fetched. Pillar scripts fetch remaining NCBI/ENA/Logan runs incrementally into C31_CACHE."

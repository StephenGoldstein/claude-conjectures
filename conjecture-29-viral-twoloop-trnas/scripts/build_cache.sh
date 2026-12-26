#!/usr/bin/env bash
# Populate C29_CACHE core pinned inputs for Conjecture #29 (viral two-looped tRNAs).
# Note: pillar scripts stream Logan S3 contigs and raw SRA reads via stdin pipes
# without writing full FASTQs or .contigs.fa.zst files to disk (peak cache ~110 MB).
set -euo pipefail

CACHE_ROOT="${C29_CACHE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/cache}"
mkdir -p "${CACHE_ROOT}/raw_inputs" \
         "${CACHE_ROOT}/p1_contigs_trna_structure" \
         "${CACHE_ROOT}/p2_inserts_splicing_bypass" \
         "${CACHE_ROOT}/p3_stats_complementarity_validation/hmms" \
         "${CACHE_ROOT}/p4_ribosome_3d_and_priorart/pdb"

echo "Populating C29_CACHE core pinned metadata at: ${CACHE_ROOT}"

# 1. Conjecture #29 live JSON snapshot (v3)
curl -fsSL "https://conjectures.claude.com/data/c/29/v3/page.json" \
  -o "${CACHE_ROOT}/raw_inputs/c29_page.json"

# 2. Rfam 15.0 RF00005 tRNA seed alignment (used to build RF00005.hmm via hmmbuild)
curl -fsSL "https://www.ebi.ac.uk/rfam/family/RF00005/alignment?acc=RF00005&format=stockholm" \
  -o "${CACHE_ROOT}/p1_contigs_trna_structure/RF00005_seed.sto"
hmmbuild --rna "${CACHE_ROOT}/p1_contigs_trna_structure/RF00005.hmm" \
  "${CACHE_ROOT}/p1_contigs_trna_structure/RF00005_seed.sto" >/dev/null

# 3. Primary RCSB PDB reference structure (7K00, 1.98 A E. coli 70S) for PyMOL cutaway
curl -fsSL "https://files.rcsb.org/download/7K00.cif.gz" \
  -o "${CACHE_ROOT}/p4_ribosome_3d_and_priorart/pdb/7K00.cif.gz"

echo "Core pinned inputs fetched. Pillar scripts stream Logan S3, AWS SRA Open Data, and fetch remaining PDB/Pfam entries incrementally into C29_CACHE."

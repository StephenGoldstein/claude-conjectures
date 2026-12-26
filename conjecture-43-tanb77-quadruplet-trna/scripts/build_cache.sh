#!/usr/bin/env bash
# Populate C43_CACHE core pinned inputs for Conjecture #43 (TANB77 four-base glycine tRNA).
# Note: pillar scripts stream large tRNA-seq/RNA-seq FASTQs and Logan contigs via stdin pipes
# without writing full raw FASTQs to disk (peak cache < 100 MB).
set -euo pipefail

CACHE_ROOT="${C43_CACHE:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/cache}"
mkdir -p "${CACHE_ROOT}/raw_inputs" \
         "${CACHE_ROOT}/p1_trna_cag465_trmd" \
         "${CACHE_ROOT}/p2_trnaseq_rnaseq" \
         "${CACHE_ROOT}/p3_frameshift_mechanism" \
         "${CACHE_ROOT}/p4_ont_mge_priorart"

echo "Populating C43_CACHE core pinned metadata at: ${CACHE_ROOT}"

# 1. Conjecture #43 live JSON snapshot
curl -fsSL "https://conjectures.claude.com/data/c/43/v1/page.json" \
  -o "${CACHE_ROOT}/raw_inputs/c43_page.json"

# 2. Rfam tRNA covariance model (RF00005) and TrmD reference structure PDB: 4YVI
curl -fsSL "https://www.ebi.ac.uk/rfam/family/RF00005/cm" \
  -o "${CACHE_ROOT}/p1_trna_cag465_trmd/RF00005.cm"
curl -fsSL "https://files.rcsb.org/download/4YVI.cif" \
  -o "${CACHE_ROOT}/p1_trna_cag465_trmd/4YVI.cif"

# 3. GTDB r232 o__TANB77 species representative list
curl -fsSL "https://gtdb-api.ecogenomic.org/taxon/o__TANB77/genomes?sp_reps_only=true" \
  -o "${CACHE_ROOT}/p1_trna_cag465_trmd/gtdb_tanb77_sp_reps.json"

echo "Core pinned inputs fetched. Pillar scripts download/stream NCBI Datasets, ENA FASTQs, and Logan S3 incrementally into C43_CACHE."

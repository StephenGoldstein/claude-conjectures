#!/usr/bin/env bash
# Tiered cache builder and C-engine compiler for Conjecture #304
# (Inherited ADAR RNA Edits in Human Retrocopies).
# Populates C304_CACHE (defaults to <conjecture_dir>/.cache).
#
# Usage:
#   bash scripts/build_cache.sh --compile   # Compile all 9 archived C engines into C304_CACHE
#   bash scripts/build_cache.sh --core      # Compile C engines + download GENCODE v44, UCSC RetroGenes v9 & hg38.2bit
#   bash scripts/build_cache.sh --mammals   # Notes for 8 paired mammal assemblies (auto-fetched by audit_mammal_znf.py)
#   bash scripts/build_cache.sh --rna       # Notes for 15 SRA runs + REDIportal v3 + PRJNA1197453
#   bash scripts/build_cache.sh --adar-loss # Notes for 43-genome ADAR-loss panel + long-read SRA runs
#   bash scripts/build_cache.sh --all       # Core + all guidance notes
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
CACHE="${C304_CACHE:-${ROOT_DIR}/.cache}"
mkdir -p "${CACHE}"

MODE="${1:---core}"

compile_c() {
  echo "[compile] Compiling all 9 archived C scanners into ${CACHE}..."
  mkdir -p "${CACHE}/bin" "${CACHE}/mammal_znf/bin" "${CACHE}/adar_loss/bin"
  CC="${CC:-clang}"
  # Pillar 2 RNA-editing & PacBio HiFi engines
  "${CC}" -O3 "${SCRIPT_DIR}/rediportal_query.c" -o "${CACHE}/bin/rediportal_query" -lz
  "${CC}" -O3 "${SCRIPT_DIR}/rna_hairpin_extract.c" -o "${CACHE}/bin/rna_hairpin_extract"
  "${CC}" -O3 "${SCRIPT_DIR}/pacbio_retro_scan.c" -o "${CACHE}/bin/pacbio_retro_scan"
  # Pillar 3 mammal hairpin & DNA-duplicate engines
  "${CC}" -O3 "${SCRIPT_DIR}/mammal_ins_v2.c" -o "${CACHE}/mammal_znf/bin/mammal_ins_v2" -lz
  "${CC}" -O3 "${SCRIPT_DIR}/dna_dup_hairpins.c" -o "${CACHE}/mammal_znf/bin/dna_dup_hairpins" -lz
  # Pillar 4 ADAR-loss young-repeat & long-read engines
  "${CC}" -O3 "${SCRIPT_DIR}/repeat_scanner.c" -o "${CACHE}/adar_loss/bin/repeat_scanner" -lz -lm
  "${CC}" -O3 "${SCRIPT_DIR}/extract_orfs.c" -o "${CACHE}/adar_loss/bin/extract_orfs" -lz
  "${CC}" -O3 "${SCRIPT_DIR}/extract_loci.c" -o "${CACHE}/adar_loss/bin/extract_loci" -lz
  "${CC}" -O3 "${SCRIPT_DIR}/longread_verifier.c" -o "${CACHE}/adar_loss/bin/longread_verifier" -lz -lm
  echo "[compile] Compiled 9/9 C engines successfully."
}

fetch_core() {
  compile_c
  echo "[core] Downloading GENCODE v44 GTF, UCSC GRCh38 ucscRetroAli9 / ucscRetroInfo9 / rmsk, and hg38.2bit..."
  mkdir -p "${CACHE}/human_retro"
  curl -fSL -C - "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz" \
    -o "${CACHE}/human_retro/gencode.v44.annotation.gtf.gz"
  curl -fSL -C - "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ucscRetroAli9.txt.gz" \
    -o "${CACHE}/human_retro/ucscRetroAli9.txt.gz"
  curl -fSL -C - "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/ucscRetroInfo9.txt.gz" \
    -o "${CACHE}/human_retro/ucscRetroInfo9.txt.gz"
  curl -fSL -C - "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/rmsk.txt.gz" \
    -o "${CACHE}/human_retro/rmsk.txt.gz"
  curl -fSL -C - "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit" \
    -o "${CACHE}/human_retro/hg38.2bit"
  echo "[core] Core annotations downloaded into ${CACHE}/human_retro/."
}

fetch_mammals() {
  echo "[mammals] scripts/audit_mammal_znf.py fetches the 14 RefSeq/GenBank assemblies (Rhesus Mmul_10, Cynomolgus, 8 mammal pairs + outgroups) via NCBI Datasets API into ${CACHE}/genomes/ and ${CACHE}/mammal_znf/."
}

fetch_rna() {
  echo "[rna] scripts/audit_rna_editing.py streams the 15 SRA runs (SRP040525, SRP125954, SRP295571, SRP317795, GSE293278, GSE99249, PRJNA1274714), REDIportal v3, HPRC v2.1 / HGSVC3 / gnomAD-SV, and 5 PRJNA1197453 PacBio Revio HiFi clones into ${CACHE}/{rnaseq,rediportal,mendez,pangenome}/."
  echo "  Warning: full 4-pillar raw caches require ~100-120 GB of temporary scratch space."
}

fetch_adar_loss() {
  echo "[adar-loss] scripts/audit_adar_loss.py downloads the 43-genome panel and streams PacBio HiFi / ONT UL long reads (SRR34474420, SRR27325392, SRR31026025, SRR18516525) into ${CACHE}/adar_loss/."
}

case "${MODE}" in
  --compile)   compile_c ;;
  --core)      fetch_core ;;
  --mammals)   fetch_mammals ;;
  --rna)       fetch_rna ;;
  --adar-loss) fetch_adar_loss ;;
  --all)       fetch_core; fetch_mammals; fetch_rna; fetch_adar_loss ;;
  *)
    echo "Usage: $0 [--compile | --core | --mammals | --rna | --adar-loss | --all]" >&2
    exit 1
    ;;
esac
echo "Done (mode=${MODE}, cache=${CACHE})."

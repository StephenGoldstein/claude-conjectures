#!/usr/bin/env bash
# Tiered cache-builder for Conjecture #4 (Solirubrobacterales GAA -> 23rd AA / homocysteate).
# Populates C4_CACHE with primary public RCSB PDB, AlphaFold DB, PRIDE, and ENA datasets
# documented in METHODS.md.
#
# Usage:
#   bash conjecture-4-soil-23rd-aa/scripts/build_cache.sh [--core] [--palsa-ms] [--farm] [--all]
#
# Tiers:
#   --core      (default) Reference PDB crystals (4AQ7, 2V0C, 1N78, 1V7C, 9K3C, 9K3O, 1IXH)
#               + representative AFDB structures (A0A1M3BLX3, A0A1M3BM49, A0A1M3BK71, D3FAT5, D3EZZ0)
#   --palsa-ms  Swedish palsa metagenome ERZ28653421 (1.08 GB gz) + PRIDE PXD009096 MGF/mzML metadata
#   --farm      Dutch farm soil peptide tables (PXD011738) + metagenomes ERZ23579035 / ERZ23832062 (381 MB gz)
#   --all       Fetch all tiers above
set -euo pipefail

CACHE_DIR="${C4_CACHE:-$(cd "$(dirname "$0")/.." && pwd)/.cache}"
mkdir -p "$CACHE_DIR/structures" "$CACHE_DIR/ms_data" "$CACHE_DIR/soliru_genomes"

DO_CORE=0
DO_PALSA=0
DO_FARM=0

if [[ $# -eq 0 ]]; then
    DO_CORE=1
else
    for arg in "$@"; do
        case "$arg" in
            --core)     DO_CORE=1 ;;
            --palsa-ms) DO_PALSA=1 ;;
            --farm)     DO_FARM=1 ;;
            --all)      DO_CORE=1; DO_PALSA=1; DO_FARM=1 ;;
            -h|--help)  sed -n '2,15p' "$0"; exit 0 ;;
            *)          echo "Unknown flag: $arg" >&2; exit 1 ;;
        esac
    done
fi

fetch_url() {
    local dest="$1"
    local url="$2"
    if [[ -s "$dest" ]]; then
        echo "[skip] $(basename "$dest") already present"
        return 0
    fi
    echo "[fetch] $(basename "$dest") <- $url"
    curl -fsSL --retry 3 --retry-delay 2 "$url" -o "${dest}.tmp"
    mv "${dest}.tmp" "$dest"
}

if [[ "$DO_CORE" -eq 1 ]]; then
    echo "=== Tier: --core (RCSB PDB crystal structures + AlphaFold DB key enzymes) ==="
    for pdb in 4AQ7 2V0C 1N78 1V7C 9K3C 9K3O 1IXH; do
        fetch_url "$CACHE_DIR/structures/${pdb}.cif" "https://files.rcsb.org/download/${pdb}.cif"
    done
    fetch_afdb() {
        local up="$1"
        local fname="$2"
        local cif_url
        cif_url=$(curl -fsSL "https://alphafold.ebi.ac.uk/api/prediction/${up}" | python3 -c "import sys,json; d=json.load(sys.stdin); print(d[0]['cifUrl'] if isinstance(d,list) and d else '')")
        if [[ -n "$cif_url" ]]; then
            fetch_url "$CACHE_DIR/structures/${fname}" "$cif_url"
        fi
    }
    fetch_afdb "A0A1M3BLX3" "AF-A0A1M3BLX3_70-9_LeuRS2.cif"
    fetch_afdb "A0A1M3BM49" "AF-A0A1M3BM49_70-9_MetM2.cif"
    fetch_afdb "A0A1M3BK71" "AF-A0A1M3BK71_70-9_canMetM.cif"
    for up in D3FAT5 D3EZZ0 A0A9X3MUZ0 A0A1M3BFK0; do
        fetch_afdb "$up" "AF-${up}.cif"
    done
fi

if [[ "$DO_PALSA" -eq 1 ]]; then
    echo "=== Tier: --palsa-ms (Swedish palsa metagenome ERZ28653421) ==="
    fetch_url "$CACHE_DIR/ms_data/ERZ28653421.fasta.gz" \
        "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ286/ERZ28653421/WOOD18-1_SAMN07125042_METAG.scaffolds.min500.fasta.gz"
    echo "[note] Run scripts/audit_ms_search.py to stream PXD009096 Palsa/Fen/Bog MGFs and indexedmzML MS1 scans on demand."
fi

if [[ "$DO_FARM" -eq 1 ]]; then
    echo "=== Tier: --farm (Dutch farm soil PXD011738 peptide tables + ERZ23579035 / ERZ23832062) ==="
    fetch_url "$CACHE_DIR/ms_data/Isolife_Sample15_Elite_SIP_Run.peptide.txt" \
        "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/11/PXD011738/Isolife_Sample15_Elite_SIP_Run.peptide.txt"
    fetch_url "$CACHE_DIR/ms_data/Isolife_Sample16_Elite_SIP_Run.peptide.txt" \
        "https://ftp.pride.ebi.ac.uk/pride/data/archive/2018/11/PXD011738/Isolife_Sample16_Elite_SIP_Run.peptide.txt"
    fetch_url "$CACHE_DIR/ms_data/ERZ23579035.fasta.gz" \
        "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ235/ERZ23579035/SRR8197394.fasta.gz"
    fetch_url "$CACHE_DIR/ms_data/ERZ23832062.fasta.gz" \
        "https://ftp.sra.ebi.ac.uk/vol1/analysis/ERZ238/ERZ23832062/SRR8196863.fasta.gz"
fi

echo "Cache ready at: $CACHE_DIR"

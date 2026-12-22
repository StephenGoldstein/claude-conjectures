#!/usr/bin/env bash
# Fetch the pinned NCBI IGH reference intervals from METHODS.md Section 1.1 into C111_CACHE
# so scripts/audit_igh_loci.py can be reproduced from a clean checkout.
set -euo pipefail

CACHE_DIR="${C111_CACHE:-$(cd "$(dirname "$0")/.." && pwd)/cache}"
mkdir -p "$CACHE_DIR"

fetch_interval() {
    local outfile="$1"
    local acc="$2"
    local start="$3"
    local stop="$4"
    local dest="$CACHE_DIR/$outfile"
    if [[ -s "$dest" ]]; then
        echo "[skip] $outfile already present"
        return 0
    fi
    local url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${acc}&rettype=fasta&retmode=text"
    if [[ -n "$start" && -n "$stop" ]]; then
        url="${url}&seq_start=${start}&seq_stop=${stop}"
    fi
    echo "[fetch] $outfile <- ${acc}:${start:-1}-${stop:-end}"
    curl -fsSL --retry 3 --retry-delay 2 "$url" -o "${dest}.tmp"
    if ! head -n 1 "${dest}.tmp" | grep -q '^>'; then
        echo "ERROR: NCBI did not return FASTA for $acc ($outfile)" >&2
        rm -f "${dest}.tmp"
        return 1
    fi
    mv "${dest}.tmp" "$dest"
    sleep 0.4
}

# Pinned intervals from METHODS.md Section 1.1
fetch_interval "hippo_primary_IGH.fna"       "NC_080189.1"        "187580000" "188313745"
fetch_interval "hap2_s3_start.fna"           "JASFZM010000003.1"  "1"         "1500000"
fetch_interval "pygmy_chr4_end.fna"          "CM041152.1"         "184000000" "185585493"
fetch_interval "pygmy_964059215_strict_ig.fna" "CAXKWH010064426.1" ""         ""
fetch_interval "dolphin_IGH.fna"             "NC_047035.1"        "1"         "620000"
fetch_interval "camel_IGH.fna"               "NC_133544.1"        "1"         "720000"
fetch_interval "cattle_IGH_start.fna"        "NC_037348.1"        "1"         "900000"
fetch_interval "pig_IGH_right.fna"           "NC_139389.1"        "136690000" "137250000"

# Pinned RCSB PDB experimental crystal structures from METHODS.md Section 1.3 (1.1 MB total)
fetch_pdb() {
    local pdb="$1"
    local dest="$CACHE_DIR/${pdb}.cif.gz"
    if [[ -s "$dest" ]]; then
        echo "[skip] ${pdb}.cif.gz already present"
        return 0
    fi
    echo "[fetch] ${pdb}.cif.gz <- RCSB PDB"
    curl -fsSL --retry 3 --retry-delay 2 "https://files.rcsb.org/download/${pdb}.cif.gz" -o "${dest}.tmp"
    mv "${dest}.tmp" "$dest"
}

fetch_pdb "7EO0"
fetch_pdb "1HZH"
fetch_pdb "5DK3"
fetch_pdb "1MEL"

echo "Cache ready at: $CACHE_DIR"
ls -lh "$CACHE_DIR"/*.fna "$CACHE_DIR"/*.cif.gz

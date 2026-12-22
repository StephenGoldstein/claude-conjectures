#!/usr/bin/env bash
# Tiered cache-builder for Conjecture #312 (Giant Segmented Plankton RNA Genome).
# Populates C312_CACHE with primary Logan S3, RCSB PDB, UniProt, and ENA files
# documented in METHODS.md Section 1.2.
#
# Usage:
#   bash conjecture-312-plankton-rna-genome/scripts/build_cache.sh [--core] [--dna] [--stranded] [--dsrna] [--all]
#
# Tiers:
#   --core      (default) 15 flagship ocean Logan c/ runs, PDB 3MMP.pdb, UniProt Swiss-Prot
#   --dna       Paired/unpaired metagenomic Logan u/ & c/ runs (Stn 67, Stn 81, Stn 201, Baltic; ~21+ GB)
#   --stranded  Raw paired-end stranded FASTQ runs via ENA (Arctic, EXPORTS, DeepDOM, CCB)
#   --dsrna     53 marine FLDS dsRNA-seq Logan c/ runs (PRJDB20418/5090/8897/14355)
#   --all       Fetch all tiers above
#
# Note: The 6 AlphaFold 3 dark-core .cif models summarized in results/af3_foldseek_dark_core.json
# are generated externally via AlphaFold Server (alphafoldserver.com) from sequences in data/rdrp_halves.faa.
set -euo pipefail

CACHE_DIR="${C312_CACHE:-$(cd "$(dirname "$0")/.." && pwd)/.cache}"
mkdir -p "$CACHE_DIR/logan" "$CACHE_DIR/refs" "$CACHE_DIR/refdb" "$CACHE_DIR/fastq" "$CACHE_DIR/dsrna"

DO_CORE=0
DO_DNA=0
DO_STRANDED=0
DO_DSRNA=0

if [[ $# -eq 0 ]]; then
    DO_CORE=1
else
    for arg in "$@"; do
        case "$arg" in
            --core)     DO_CORE=1 ;;
            --dna)      DO_DNA=1 ;;
            --stranded) DO_STRANDED=1 ;;
            --dsrna)    DO_DSRNA=1 ;;
            --all)      DO_CORE=1; DO_DNA=1; DO_STRANDED=1; DO_DSRNA=1 ;;
            -h|--help)  sed -n '2,18p' "$0"; exit 0 ;;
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

fetch_logan_c() {
    local acc="$1"
    local outdir="$2"
    fetch_url "${outdir}/${acc}.contigs.fa.zst" \
        "https://logan-pub.s3.amazonaws.com/c/${acc}/${acc}.contigs.fa.zst"
}

fetch_logan_u() {
    local acc="$1"
    local outdir="$2"
    fetch_url "${outdir}/${acc}.unitigs.fa.zst" \
        "https://logan-pub.s3.amazonaws.com/u/${acc}/${acc}.unitigs.fa.zst"
}

if [[ "$DO_CORE" -eq 1 ]]; then
    echo "=== Tier: --core (15 flagship Logan c/ runs + PDB 3MMP + Swiss-Prot) ==="
    CORE_RUNS=(
        ERR1740120 ERR1740121
        ERR1719296 ERR1719416 ERR1719253 ERR1719287
        SRR39733258
        ERR15133526 ERR15133527
        SRR29179197
        ERR6349731 ERR6349735
        ERR6349682 ERR1711972 ERR550514
    )
    for acc in "${CORE_RUNS[@]}"; do
        fetch_logan_c "$acc" "$CACHE_DIR/logan"
    done
    fetch_url "$CACHE_DIR/refs/3MMP.pdb" "https://files.rcsb.org/download/3MMP.pdb"
    fetch_url "$CACHE_DIR/refdb/uniprot_sprot.fasta.gz" \
        "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/complete/uniprot_sprot.fasta.gz"
fi

if [[ "$DO_DNA" -eq 1 ]]; then
    echo "=== Tier: --dna (paired/unpaired metagenomic Logan u/ & c/ runs) ==="
    fetch_logan_u "ERR599295"  "$CACHE_DIR/logan"
    fetch_logan_u "ERR1726530" "$CACHE_DIR/logan"
    for acc in ERR599238 ERR4691674 ERR4691676 ERR16844424 ERR16864512; do
        fetch_logan_c "$acc" "$CACHE_DIR/logan"
    done
fi

if [[ "$DO_STRANDED" -eq 1 ]]; then
    echo "=== Tier: --stranded (raw paired-end stranded FASTQ runs via ENA) ==="
    STRANDED_RUNS=(
        SRR39733258
        SRR30847563 SRR30847564 SRR30847567 SRR30847569
        SRR6233161 SRR6233163 SRR6233174 SRR6233274
        SRR40458601
    )
    for acc in "${STRANDED_RUNS[@]}"; do
        urls=$(curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${acc}&result=read_run&fields=fastq_ftp&format=tsv" | tail -n +2 | tr ';' '\n')
        for ftp_path in $urls; do
            [[ -z "$ftp_path" ]] && continue
            fetch_url "$CACHE_DIR/fastq/$(basename "$ftp_path")" "https://${ftp_path}"
        done
    done
fi

if [[ "$DO_DSRNA" -eq 1 ]]; then
    echo "=== Tier: --dsrna (53 marine FLDS dsRNA-seq Logan c/ runs) ==="
    for prj in PRJDB20418 PRJDB5090 PRJDB8897 PRJDB14355; do
        runs=$(curl -fsSL "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${prj}&result=read_run&fields=run_accession&format=tsv" | tail -n +2)
        for acc in $runs; do
            [[ -z "$acc" ]] && continue
            fetch_logan_c "$acc" "$CACHE_DIR/dsrna" || echo "[warn] $acc not in Logan c/" >&2
        done
    done
fi

echo "Cache ready at: $CACHE_DIR"

#!/usr/bin/env bash
# Fetch pinned external public inputs into $C216_CACHE/shared for clean-checkout replay.
# Run from the repository root:
#   export C216_CACHE=/tmp/c216_cache
#   bash conjecture-216-asgard-rna-viruses/scripts/build_cache.sh
set -euo pipefail

CACHE_ROOT="${C216_CACHE:-/tmp/c216_cache}"
SHARED="$CACHE_ROOT/shared"
mkdir -p "$CACHE_ROOT"/{p1,p2,p3,p4} "$SHARED"/{logan_rna,sokp01_genomes,GCA_019057865.1}

echo "=== Conjecture #216 Cache Builder ($CACHE_ROOT) ==="

# 1. Fetch GTDB f__SOKP01 genome accession list (196 MAGs)
if [ ! -s "$SHARED/gtdb_sokp01_genomes.json" ]; then
  echo "[1/5] Fetching GTDB f__SOKP01 accession list..."
  curl -fsSL "https://gtdb-api.ecogenomic.org/taxon/f__SOKP01/genomes?sp_reps_only=false" \
    | python3 -c '
import json, re, sys
raw = json.load(sys.stdin)
accs = sorted({re.sub(r"^(GB_|RS_)", "", x["accession"] if isinstance(x, dict) else x) for x in raw})
print(json.dumps(accs, indent=2))
' > "$SHARED/gtdb_sokp01_genomes.json"
fi
echo "  f__SOKP01 accessions: $(python3 -c "import json; print(len(json.load(open('$SHARED/gtdb_sokp01_genomes.json'))))")"

# 2. Fetch Aarhus Bay sediment BioProject PRJNA1021937 run metadata from ENA
if [ ! -s "$SHARED/prjna1021937_runs.tsv" ]; then
  echo "[2/5] Fetching PRJNA1021937 run metadata from ENA..."
  curl -fsSL \
    "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA1021937&result=read_run&fields=run_accession,sample_accession,sample_alias,sample_title,experiment_title,library_strategy,library_source,library_layout,read_count,base_count&format=tsv" \
    -o "$SHARED/prjna1021937_runs.tsv"
fi

# 3. Fetch anchor Lokiarchaeia genome GCA_019057865.1 via NCBI Datasets API
if [ ! -s "$SHARED/GCA_019057865.1/GCA_019057865.1_ASM1905786v1_genomic.fna" ]; then
  echo "[3/5] Fetching GCA_019057865.1 genome assembly..."
  TMPZIP="$(mktemp "$CACHE_ROOT/gca019057865.XXXXXX.zip")"
  curl -fsSL \
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/GCA_019057865.1/download?include_annotation_type=GENOME_FASTA" \
    -o "$TMPZIP"
  unzip -qo "$TMPZIP" -d "$CACHE_ROOT/tmp_gca019057865"
  cp "$CACHE_ROOT"/tmp_gca019057865/ncbi_dataset/data/GCA_019057865.1/*.fna "$SHARED/GCA_019057865.1/"
  cp "$CACHE_ROOT"/tmp_gca019057865/ncbi_dataset/data/assembly_data_report.jsonl "$SHARED/GCA_019057865.1/"
  rm -rf "$TMPZIP" "$CACHE_ROOT/tmp_gca019057865"
fi

# 4. Fetch all 196 GTDB f__SOKP01 genome FASTAs and NCBI assembly reports (in 2 batches of 100)
echo "[4/5] Checking 196 GTDB f__SOKP01 genome FASTAs..."
python3 - "$SHARED/gtdb_sokp01_genomes.json" "$SHARED" <<'PY'
import json, shutil, subprocess, sys, tempfile, urllib.request
from pathlib import Path

accs = json.load(open(sys.argv[1]))
shared = Path(sys.argv[2])
out_dir = shared / "sokp01_genomes"
out_dir.mkdir(parents=True, exist_ok=True)

for offset in range(0, len(accs), 100):
    batch = accs[offset:offset + 100]
    if not batch:
        continue
    report_path = shared / f"sokp01_reports_{offset}.jsonl"
    missing = [a for a in batch if not (out_dir / f"{a}.fna").exists()]
    if not missing and report_path.exists():
        continue
    url = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/download"
    payload = json.dumps({"accessions": batch, "include_annotation_type": ["GENOME_FASTA"]}).encode()
    req = urllib.request.Request(url, data=payload, headers={"Content-Type": "application/json"})
    with tempfile.TemporaryDirectory() as td:
        zp = Path(td) / "batch.zip"
        with urllib.request.urlopen(req, timeout=300) as r, open(zp, "wb") as w:
            shutil.copyfileobj(r, w)
        subprocess.run(["unzip", "-qo", str(zp), "-d", td], check=True)
        data_root = Path(td) / "ncbi_dataset" / "data"
        rep = data_root / "assembly_data_report.jsonl"
        if rep.exists():
            shutil.copy2(rep, report_path)
        for fna in data_root.glob("GC*/*.fna"):
            shutil.copy2(fna, out_dir / f"{fna.parent.name}.fna")
print(f"  f__SOKP01 FASTAs present: {len(list(out_dir.glob('*.fna')))}")
PY

# 5. Fetch the 19 pinned Logan viral-target RNA assemblies (contigs.fa.zst)
PINNED_LOGAN_RUNS=(
  DRR851383
  ERR14949582
  ERR14949589
  SRR10482247
  SRR11828459
  SRR11829101
  SRR11829260
  SRR12659085
  SRR14039795
  SRR25689500
  SRR26215706
  SRR26215707
  SRR31926114
  SRR31926116
  SRR31926130
  SRR31926143
  SRR31926144
  SRR7004411
  SRR7286715
)

echo "[5/5] Fetching 19 pinned Logan RNA assemblies into $SHARED/logan_rna/..."
for run in "${PINNED_LOGAN_RUNS[@]}"; do
  dest="$SHARED/logan_rna/${run}.contigs.fa.zst"
  if [ ! -s "$dest" ]; then
    echo "  Downloading ${run}.contigs.fa.zst..."
    curl -fsSL "https://logan-pub.s3.amazonaws.com/c/${run}/${run}.contigs.fa.zst" -o "${dest}.part"
    mv "${dest}.part" "$dest"
  fi
done

echo "Done. Shared inputs ready under $SHARED."

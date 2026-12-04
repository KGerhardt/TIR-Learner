#!/bin/bash
# Pacific white shrimp timing sets for Fig 2A (v3 vs v4 on one machine). Run once, on a login node:
#   BENCH_CONFIG=config.osc.sh bash get_shrimp.sh                    # the original test files in $SHRIMP_SRC
#   BENCH_CONFIG=config.osc.sh bash get_shrimp.sh /path/to/shrimps   # ... or in this folder
# Set SHRIMP_SRC in the config (the path names the allocation, so it stays out of git). With neither set:
# fallback, NCBI download + seeded subsets.
# With a folder: every *shrimp*.fa / .fasta / .fna (optionally .gz) in it becomes one timing genome, named by
# its file name; files are linked (gzipped ones unpacked) into $BENCH_ROOT/data/shrimp, not altered.
# Without: GCF_003789085.1 from NCBI (md5 checked) plus seeded ~312 / ~640 Mbp subsets of whole contigs.
# Writes $BENCH_ROOT/data/shrimp/MANIFEST.tsv (bytes, sequences, total bp, sha256) and $SHRIMP_TSV.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
ACC="GCF_003789085.1"     # Litopenaeus vannamei (Zhang et al. 2019), contig N50 87.4 kbp
SEED=2026
OUT="$BENCH_ROOT/data/shrimp"; mkdir -p "$OUT"; cd "$OUT"

SRC="${1:-${SHRIMP_SRC:-}}"
NAMES=()
if [ -n "$SRC" ]; then
  ACC="$(readlink -f "$SRC")"
  shopt -s nullglob
  for f in "$SRC"/*shrimp*.{fa,fasta,fna}{,.gz}; do
    n=$(basename "$f"); n=${n%.gz}; n=${n%.*}; n=${n//[^A-Za-z0-9_.-]/_}
    if [[ "$f" == *.gz ]]; then [ -s "$n.fa" ] || { gunzip -c "$f" > "$n.fa.part" && mv "$n.fa.part" "$n.fa"; }
    else ln -sfn "$(readlink -f "$f")" "$n.fa"; fi
    NAMES+=("$n")
  done
  [ ${#NAMES[@]} -gt 0 ] || { echo "no *shrimp*.fa/.fasta/.fna(.gz) files in $SRC"; exit 1; }
else
  if [ ! -s shrimp_full.fa ]; then
    BASE="https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/789/085"
    DIR=$(curl -fsSL "$BASE/" | grep -o "${ACC//./\\.}_[^/\"]*" | head -n 1)
    [ -n "$DIR" ] || { echo "could not find $ACC under $BASE"; exit 1; }
    URL="$BASE/$DIR/${DIR}_genomic.fna.gz"
    echo "downloading $URL"
    curl -fL --retry 5 --retry-delay 10 -s -o shrimp_full.fa.gz.part "$URL"
    curl -fsSL "$BASE/$DIR/md5checksums.txt" -o md5checksums.txt
    want=$(awk -v f="./${DIR}_genomic.fna.gz" '$2 == f {print $1}' md5checksums.txt)
    [ "$(md5sum shrimp_full.fa.gz.part | cut -d' ' -f1)" = "$want" ] || { echo "md5 mismatch for $URL"; exit 1; }
    gunzip -c shrimp_full.fa.gz.part > shrimp_full.fa.part && mv shrimp_full.fa.part shrimp_full.fa && rm shrimp_full.fa.gz.part
    echo "$URL" > SOURCE_URL
  fi
  for t in 312 640; do
    [ -s "shrimp_${t}M.fa" ] && continue
    python3 -I "$HERE/subset_genome.py" shrimp_full.fa "${t}000000" "$SEED" > "shrimp_${t}M.fa.part" 2> "shrimp_${t}M.subset.log"
    mv "shrimp_${t}M.fa.part" "shrimp_${t}M.fa"; cat "shrimp_${t}M.subset.log"
  done
  NAMES=(shrimp_312M shrimp_640M shrimp_full)
fi

: > genomes.tsv.new
printf 'name\tsource\tbytes\tsequences\ttotal_bp\tsha256\n' > MANIFEST.tsv
for n in "${NAMES[@]}"; do
  printf '%s\t%s\t%s\n' "$n" "$OUT/$n.fa" none >> genomes.tsv.new
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$n" "$ACC$([ -z "$SRC" ] && echo ",seed=$SEED")" "$(stat -L -c %s "$n.fa")" "$(grep -c '^>' "$n.fa")" \
    "$(awk '!/^>/ {n += length($0)} END {print n}' "$n.fa")" \
    "$(sha256sum "$n.fa" | cut -d' ' -f1)" >> MANIFEST.tsv
done
mv genomes.tsv.new "$SHRIMP_TSV"
column -t MANIFEST.tsv
echo "wrote $SHRIMP_TSV"

#!/bin/bash
# Pacific white shrimp timing sets for Fig 2A (v3 vs v4 on one machine): the full assembly and two
# seeded subsets of whole contigs, ~312 and ~640 Mbp, as in the v3 development tests. The original
# subsets are not kept, so these are regenerated (seed below). Run once, on a login node:
#   BENCH_CONFIG=config.osc.sh bash get_shrimp.sh
# Files: $BENCH_ROOT/data/shrimp/{shrimp_full,shrimp_312M,shrimp_640M}.fa, MANIFEST.tsv, and $SHRIMP_TSV.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
source "$HERE/${BENCH_CONFIG:-config.sh}"
source "$HERE/common.sh"
require BENCH_ROOT
ACC="GCF_003789085.1"     # Litopenaeus vannamei (Zhang et al. 2019), contig N50 87.4 kbp
SEED=2026
OUT="$BENCH_ROOT/data/shrimp"; mkdir -p "$OUT"; cd "$OUT"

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

: > genomes.tsv.new
printf 'name\taccession\tbytes\tsequences\tsha256\n' > MANIFEST.tsv
for n in shrimp_312M shrimp_640M shrimp_full; do
  printf '%s\t%s\t%s\n' "$n" "$OUT/$n.fa" none >> genomes.tsv.new
  printf '%s\t%s\t%s\t%s\t%s\n' "$n" "$ACC (seed $SEED)" "$(stat -c %s "$n.fa")" "$(grep -c '^>' "$n.fa")" \
    "$(sha256sum "$n.fa" | cut -d' ' -f1)" >> MANIFEST.tsv
done
mv genomes.tsv.new "$SHRIMP_TSV"
column -t MANIFEST.tsv
echo "wrote $SHRIMP_TSV"
